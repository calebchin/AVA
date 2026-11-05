#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0195 (chr2:8550639 G>A).

Changes vs. shared script (read-only; shared script untouched):
  1. Also profile REF reads: end-distance distribution, NM distribution, softclip,
     fragment starts -- so the alt reads' end-of-read distances can be compared
     against what reference reads at the same site look like (is 6/6 alt reads
     within 30bp of an end unusual for this depth/locus?), and background NM.
  2. Neighbouring-context window scan: for reads covering the locus, count
     mismatches/indels in a +/-50bp window from the read's own CIGAR/MD-style
     comparison against the reference (via pysam.get_aligned_pairs with reference
     sequence absent -> use NM and CIGAR indel positions instead) and report
     nearby indel/skip events in CIGARs at/around the site.
  3. Fragment-level view of the alt reads: group by (ref_start, is_reverse) to
     separate fragments and mates; report whether both mates of any fragment
     support the alt.
  4. Per-read alt table extended with mate info (mate_start, insert size).
"""
import argparse, json, os, sys, statistics as st
import pysam
SCRIPTS_DIR = os.path.dirname(os.path.abspath("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts/extract_pileup_features.py"))
sys.path.insert(0, SCRIPTS_DIR)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

WINDOW = 50


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    # extended window pileup to catch nearby indel/skip events in CIGARs
    for col in bam.pileup(chrom, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if col.reference_pos == pos0:
                qpos = pr.query_position
                base = bq = None
                if qpos is not None and aln.query_sequence is not None:
                    base = aln.query_sequence[qpos].upper()
                    bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                                  is_rev=bool(aln.is_reverse),
                                  end_dist=min(qpos, (aln.query_length or len(aln.query_sequence)) - 1 - qpos) if qpos is not None else None,
                                  nm=nm,
                                  ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                                  mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                                  tlen=int(aln.template_length),
                                  dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                                  supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                                  readname=aln.query_name))

    def is_primary(r):
        return not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])

    prim = [r for r in reads if is_primary(r) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]

    # CIGAR indel/skip scan over reads covering the locus (artifact context)
    indel_events = []
    for aln in bam.fetch(chrom, pos0 - WINDOW, pos0 + WINDOW + 1):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if aln.cigartuples:
            for op, ln in aln.cigartuples:
                if op in (1, 2):
                    indel_events.append(dict(op="ins" if op == 1 else "del", ln=ln,
                                             start=int(aln.reference_start),
                                             strand="-" if aln.is_reverse else "+"))
    ref_read_enddist = sorted(r["end_dist"] for r in ref_r)
    frac30_ref = round(sum(1 for d in ref_read_enddist if d <= 30) / len(ref_r), 3) if ref_r else None

    # fragment-level alt view
    frags = {}
    for r in alt_r:
        key = (r["ref_start"], r["is_rev"])
        frags.setdefault(key, []).append(r)
    frag_starts = sorted({r["ref_start"] for r in alt_r})

    return dict(
        primary_depth=len(ref_r) + len(alt_r),
        alt_count=len(alt_r),
        ref_enddist=_agg([r["end_dist"] for r in ref_r]),
        ref_enddist_all=ref_read_enddist,
        ref_frac_within30=frac30_ref,
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_enddist=_agg([r["end_dist"] for r in alt_r]),
        alt_nm=_agg([r["nm"] for r in alt_r]),
        alt_frag_starts=frag_starts,
        alt_distinct_frag_start_count=len(frag_starts),
        alt_frag_groups=[dict(start=k[0], rev=k[1], n=len(v),
                              readnames=[x["readname"] for x in v]) for k, v in frags.items()],
        ref_indel_events_in_window=len([e for e in indel_events if abs(e["start"] - pos0) <= WINDOW]),
        indel_events=sum([e for e in indel_events if abs(e["start"] - pos0) <= WINDOW], []),
        per_read=[dict(name=r["readname"], strand="-" if r["is_rev"] else "+", bq=r["bq"],
                       mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"],
                       start=r["ref_start"], end=r["ref_end"], mate=r["mate_start"],
                       tlen=r["tlen"]) for r in alt_r],
        per_read_ref_sample=[dict(strand="-" if r["is_rev"] else "+", bq=r["bq"],
                                  end_dist=r["end_dist"], nm=r["nm"], start=r["ref_start"])
                             for r in ref_r[:60]],
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", note="modified-copy diagnostics")
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    t = report["tumor"]
    print("TUMOR  refNM=", t["ref_nm"], "refEndDist(med/min/max)=", t["ref_enddist"]["median"], t["ref_enddist"]["min"], t["ref_enddist"]["max"], "refFrac<=30bp=", t["ref_frac_within30"])
    print("TUMOR  altEndDist=", t["alt_enddist"], "altNM=", t["alt_nm"])
    print("TUMOR  altFragStarts=", t["alt_frag_starts"], "n=", t["alt_distinct_frag_start_count"])
    print("TUMOR  fragGroups=", json.dumps(t["alt_frag_groups"]))
    print("TUMOR  indelsWindow=", t["ref_indel_events_in_window"], t["indel_events"])
    for r in t["per_read"]:
        print("  altRead:", r)
    n = report["normal"]
    print("NORMAL altFragStarts=", n["alt_frag_starts"], "refFrac<=30=", n["ref_frac_within30"], "refNM=", n["ref_nm"])


if __name__ == "__main__":
    main()