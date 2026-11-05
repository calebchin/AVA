#!/usr/bin/env python
"""VAR0163 custom extractor -- modified copy of the shared
extract_pileup_features.py (kept read-only). Changes made for THIS variant:
  1. ref-read NM distribution at the locus (tumor+normal) as baseline vs alt-read NM
  2. full per-alignment mismatch detail for alt-supporting reads: where each
     NM mismatch sits along the read (end-loading vs even spread)
  3. +/-5bp window pileup: neighboring variant-like signal / local consensus context
  4. mate-pair check: does the alt read's mate anchor the locus, and what does it show
  5. wider (100bp) alt-allele scan in tumor and normal: is the alt read base seen
     at other nearby positions (read-misplacement signature)
Only alignment files via bam_access are read. No labels/annotations.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def mismatches(aln):
    """List of (reference_pos0, query_base, ref_base, bq) mismatches vs the read's MD-free
    approach: compare query to pileup consensus is circular; instead use NM+MD tags."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    # parse MD: numbers/matches, letters = mismatches, ^I del
    ref_pos = aln.reference_start
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
            i += 1
            continue
        if c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            ref_pos += int(num or 0) + (j - i - 1)
            num = ""
            i = j
            continue
        ref_pos += int(num or 0)
        num = ""
        # one or more mismatch letters follow
        while i < len(md) and md[i].isalpha() and md[i] != "^":
            rbase = md[i].upper()
            qpos = ref_pos - aln.reference_start
            if aln.query_sequence is not None and 0 <= qpos < len(aln.query_sequence):
                qb = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                out.append(dict(ref_pos1=ref_pos + 1, qpos0=qpos, ref=rbase, query=qb, bq=bq))
            ref_pos += 1
            i += 1
    return out


def window_profile(bam, chrom, pos1, width=5):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0 - width, pos0 + width + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if not (pos0 - width <= col.reference_pos <= pos0 + width):
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts.setdefault(b, [0, []])
            counts[b][0] += 1
            if int(aln.mapping_quality) >= 30:
                counts[b][1].append((int(aln.mapping_quality), int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else 0, aln.query_name))
        rows.append(dict(pos1=col.reference_pos + 1,
                         counts={b: v[0] for b, v in sorted(counts.items())},
                         best_alt_names={b: v[1] for b, v in counts.items() if b not in ("A", "C", "G", "T", "N") or True} if False else None))
    return rows


def consensus_context(bam, chrom, pos1, width=10):
    """Local consensus from high-MQ primary reads (proxy for reference neighborhood)."""
    pos0 = pos1 - 1
    seq = {}
    for col in bam.pileup(chrom, pos0 - width, pos0 + width + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if (aln.is_duplicate or aln.is_secondary or aln.is_supplementary
                    or aln.is_qcfail or aln.mapping_quality < 30):
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            seq[col.reference_pos + 1] = max(counts.items(), key=lambda kv: kv[1])[0]
    return seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ref = a.ref.upper(); alt = a.alt.upper(); pos0 = a.pos - 1

    report = dict(variant_id="VAR0163", locus=f"{a.chrom}:{a.pos}")
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    site = dict()
    for tag, bam in (("tumor", bt), ("normal", bn)):
        alt_detail = []
        ref_nms = []
        alt_names = set()
        for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                nm = None
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    pass
                mdm = mismatches(aln)
                rec = dict(name=aln.query_name, base=b, mapq=int(aln.mapping_quality),
                           is_rev=aln.is_reverse, nm=nm, mismatch_positions=(mdm if mdm is not None else None),
                           start=aln.reference_start, end=aln.reference_end,
                           cigartuples=aln.cigartuples)
                if b == ref and mdm is not None:
                    ref_nms.append(nm if nm is not None else len(mdm))
                if b == alt:
                    alt_names.add(aln.query_name)
                    alt_detail.append(rec)
        # find the mate of the alt read
        mate_info = []
        for rec in alt_detail:
            aln_iter = bam.fetch(contig=a.chrom, start=max(0, rec["start"] - 500), end=rec["end"] + 500)
            for aln in aln_iter:
                if aln.query_name == rec["name"] and aln.next_reference_start == rec["start"]:
                    continue
                if aln.query_name == rec["name"]:
                    mdm = mismatches(aln)
                    base_at_site = None
                    if aln.reference_start <= pos0 < (aln.reference_end or 0) and aln.query_sequence is not None:
                        refpos = pos0
                        qp = None
                        rpos = aln.reference_start
                        for op, l in (aln.cigartuples or []):
                            if op in (0, 7, 8):
                                if rpos <= refpos < rpos + l:
                                    qp = refpos - rpos + (qp if False else 0) if False else None
                            if op in (0, 7, 8):
                                pass
                    # simpler: use get_aligned_pairs
                    try:
                        pairs = aln.get_aligned_pairs(matches_only=True)
                        qpos_at_site = dict((rp, qp) for rp, qp in pairs).get(pos0)
                        base_at_site = aln.query_sequence[qpos_at_site].upper() if qpos_at_site is not None else None
                    except Exception:
                        pass
                    mate_info.append(dict(name=aln.query_name, mate_is_reverse=aln.is_reverse,
                                          primary=not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail),
                                          base_at_site=base_at_site, mapq=int(aln.mapping_quality),
                                          nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                                          start=aln.reference_start, overlaps_site=(aln.reference_start <= pos0 < (aln.reference_end or 0))))
        window = {"tumor": window_profile(bt, a.chrom, a.pos), "normal": window_profile(bn, a.chrom, a.pos)}
        report[tag] = dict(alt_read_detail=alt_detail, ref_nm=ref_nms, mate_info=mate_info, window=window[tag])
        # 100bp alt allele scan
        lo, hi = pos0 - 100, pos0 + 100
        scan = []
        for col in bam.pileup(a.chrom, lo, hi, truncate=False, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            c = {b: 0 for b in "ACGTN"}
            tot = 0
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.mapping_quality < 20:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                c[b] = c.get(b, 0) + 1
                tot += 1
            if c.get(alt, 0) >= 2:
                scan.append(dict(pos1=col.reference_pos + 1, total=tot, alt_count=c[alt],
                                 reflike_count=tot - c[alt]))
        report[tag]["alt_scan_100bp"] = scan
        seq = consensus_context(bam, a.chrom, a.pos)
        report[tag]["local_consensus"] = "".join(seq.get(p, "?") for p in range(a.pos - 10, a.pos + 11))
        report[tag]["local_consensus_anchor"] = dict(start1=a.pos - 10)

    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    # compact console summary
    for tag in ("tumor", "normal"):
        r = report[tag]
        refnm = r["ref_nm"]
        print(f"{tag}: ref_nm n={len(refnm)} med={st.median(refnm) if refnm else None} max={max(refnm) if refnm else None}")
        for d in r["alt_read_detail"]:
            print(f"  ALT read {d['name']} base_mapq={d['mapq']} nm={d['nm']} start={d['start']} end={d['end']} "
                  f"cigar={d['cigartuples']} mism={d['mismatch_positions']}")
        for m in r["mate_info"]:
            print(f"  MATE {m}")
        print(f"  local_consensus(11bp,{r['local_consensus_anchor']['start1']}..): {r['local_consensus']}")
        print(f"  alt_scan_100bp(alt>=2): {r['alt_scan_100bp']}")
        for row in r["window"]:
            print(f"  win {row['pos1']}: {row['counts']}")


if __name__ == "__main__":
    main()