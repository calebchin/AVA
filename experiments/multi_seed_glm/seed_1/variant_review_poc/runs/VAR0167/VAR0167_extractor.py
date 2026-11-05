#!/usr/bin/env python
"""VAR0167 custom extractor v5 (ONE pileup per sample; every per-read feature is
taken directly from the pileup's alignment objects -- MD / NM / CIGAR tags are all
present there, so no fetch() calls are made at all; the earlier fetch-based version
streamed the whole remote BAM and hung).

Features beyond the shared extractor:
  1. per-alt-read: pos_from_left/right, frac_along_read, close-to-end (<10bp) flag.
  2. MD tag: mismatches within +/-50bp per alt read (local misalignment context).
  3. MATE CROSS-CHECK: reads sharing a query_name at the site (both mates span it).
  4. NEIGHBOURHOOD: per-position non-ref counts +/-10bp from the same pileup.
  5. NEARBY INDELS: CIGAR I/D length overlapping +/-10bp per read.
"""
import argparse, json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CH = "chr10"
POS1 = 132378892
POS0 = POS1 - 1
REF = "T"
ALT = "C"


def md_mismatches(aln, out):
    try:
        md = str(aln.get_tag("MD"))
    except (KeyError, ValueError):
        return None
    refpos = aln.reference_start
    i, num = 0, ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        else:
            if num:
                refpos += int(num); num = ""
            if c == "^":
                while i + 1 < len(md) and md[i + 1].isalpha():
                    i += 1
                if abs(refpos - POS0) <= 50:
                    out.append([refpos - POS0, "DEL"])
                refpos += 1
            elif c.isalpha():
                if abs(refpos - POS0) <= 50:
                    out.append([refpos - POS0, c])
                refpos += 1
        i += 1
    return out


def analyze(bam, tag):
    entries = []
    nb = {off: dict(depth=0, ref_cnt=0, alt_cnt=0, nonref=0, detail={})
          for off in range(-10, 11)}
    nb_del = {off: 0 for off in range(-10, 11)}
    pileup_errors = 0
    for col in bam.pileup(CH, POS0 - 12, POS0 + 12, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if not (POS0 - 10 <= rp <= POS0 + 10):
            continue
        off = rp - POS0
        for pr in col.pileups:
            try:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None:
                    rp2 = a.reference_start
                    for op, l in (a.cigartuples or []):
                        if op == 2 and rp2 <= rp < rp2 + l:
                            nb_del[off] += 1
                        if op in (0, 2, 3, 7, 8):
                            rp2 += l
                    continue
                b = a.query_sequence[qpos].upper() if a.query_sequence else "?"
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                nb[off]["depth"] += 1
                if b == REF:
                    nb[off]["ref_cnt"] += 1
                else:
                    nb[off]["nonref"] += 1
                    nb[off]["detail"][b] = nb[off]["detail"].get(b, 0) + 1
                    if b == ALT:
                        nb[off]["alt_cnt"] += 1
                if rp == POS0:
                    try:
                        nm = int(a.get_tag("NM"))
                    except KeyError:
                        nm = None
                    mism50 = []
                    md_mismatches(a, mism50)
                    indel_near = 0
                    rp2 = a.reference_start
                    for op, l in (a.cigartuples or []):
                        if op in (1, 2) and abs(rp2 - POS0) <= 10:
                            indel_near += l
                        if op in (0, 2, 3, 7, 8):
                            rp2 += l
                    entries.append(dict(
                        name=a.query_name, base=b, bq=bq, mapq=int(a.mapping_quality),
                        is_rev=bool(a.is_reverse), is_read1=bool(a.is_read1), nm=nm,
                        ref_start=int(a.reference_start),
                        pos_left=qpos, pos_right=a.query_length - 1 - qpos,
                        frac_along=round(qpos / max(a.query_length - 1, 1), 3),
                        n_mism_within50=len(mism50), mism_offsets50=mism50,
                        indel_bp_near10=indel_near,
                        softclip=sum(l for op, l in (a.cigartuples or []) if op == 4),
                        dup=bool(a.is_duplicate),
                        secondary=bool(a.is_secondary or a.is_supplementary)))
            except RuntimeError:
                pileup_errors += 1
                continue
    prim = [e for e in entries if e["base"] is not None]
    alts = [e for e in prim if e["base"] == ALT]
    by_name = {}
    for e in prim:
        by_name.setdefault(e["name"], []).append(e)
    mate_pairs = []
    for e in alts:
        for o in by_name.get(e["name"], []):
            if o is not e:
                mate_pairs.append(dict(name=e["name"],
                                       own=("+" if not e["is_rev"] else "-"),
                                       own_bq=e["bq"],
                                       mate=("+" if not o["is_rev"] else "-"),
                                       mate_base=o["base"], mate_bq=o["bq"],
                                       mate_mapq=o["mapq"]))
    neighborhood = [dict(offset=k, **nb[k], del_reads=nb_del[k]) for k in sorted(nb)]
    return dict(tag=tag, n_locus_entries=len(prim), alt_reads=alts,
                mate_pairs=mate_pairs, pileup_errors=pileup_errors,
                neighborhood=neighborhood)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    allout = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        allout[tag] = analyze(bam, tag)
        bam.close()
        with open(args.out, "w") as fh:
            json.dump(allout, fh, indent=2, default=str)
        print(f"===== {tag.upper()} =====")
        for d in allout[tag]["alt_reads"]:
            print(json.dumps(d, default=str))
        print("mate_pairs:", json.dumps(allout[tag]["mate_pairs"], default=str))
        print("locus_entries:", allout[tag]["n_locus_entries"],
              "pileup_errors:", allout[tag]["pileup_errors"])
        print("neighbourhood: off depth ref alt nonref detail dels")
        for v in allout[tag]["neighborhood"]:
            print(f"  {v['offset']:+d}: d={v['depth']} ref={v['ref_cnt']} alt={v['alt_cnt']} "
                  f"nonref={v['nonref']} det={v['detail']} dels={v['del_reads']}")


if __name__ == "__main__":
    main()