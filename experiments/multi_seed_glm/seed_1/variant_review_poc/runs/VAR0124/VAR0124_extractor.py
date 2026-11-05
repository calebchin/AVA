#!/usr/bin/env python
"""Modified copy of the shared extractor for VAR0124 (chr8:73953148 T>A).

Changes vs scripts/extract_pileup_features.py:
  * per-alt-read QNAME / read length / query-position / mate-start, to detect
    mate-pair overlap (same fragment counted twice by ignore_overlaps=False)
    and to see where in the read the alt base sits
  * fragment-level alt support (distinct QNAMEs, distinct (start,mate) pairs)
  * ref-read NM/bq/mapq distributions for comparison with alt reads
  * alt-read CIGAR detail: indel or mismatch clustering near the variant slot
  * forward-read presence/absence check at the site for both samples
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 73953148, "T", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0124/evidence_extra.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=float(st.median(vals)),
                min=float(min(vals)), max=float(max(vals)))


def profile(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = qlen = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
                if qlen:
                    end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                mate_start = aln.next_reference_start
            except Exception:
                mate_start = None
            rows.append(dict(
                qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen, end_dist=end_dist,
                nm=nm, ref_start=int(aln.reference_start), mate_start=mate_start,
                read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                cigartuples=aln.cigartuples if base == ALT else None,
                md=None))
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"]) and r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]
    out = dict(total=len(rows), primary=len(prim),
               fwd_primary=sum(1 for r in prim if not r["is_rev"]),
               rev_primary=sum(1 for r in prim if r["is_rev"]),
               alt_table=[dict(qname=r["qname"], strand="-" if r["is_rev"] else "+", bq=r["bq"],
                               mapq=r["mapq"], qpos=r["qpos"], qlen=r["qlen"],
                               end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
                               mate_start=r["mate_start"],
                               mate_role=("R1" if r["read1"] else "R2" if r["read2"] else "?"),
                               cigar=r["cigartuples"]) for r in alt_r],
               alt_distinct_qnames=len({r["qname"] for r in alt_r}),
               alt_nm=agg([r["nm"] for r in alt_r]),
               alt_bq=agg([r["bq"] for r in alt_r]),
               alt_mapq=agg([r["mapq"] for r in alt_r]),
               alt_end_dist=agg([r["end_dist"] for r in alt_r]),
               ref_nm=agg([r["nm"] for r in ref_r]),
               ref_bq=agg([r["bq"] for r in ref_r]),
               ref_mapq=agg([r["mapq"] for r in ref_r]),
               ref_end_dist=agg([r["end_dist"] for r in ref_r]),
               ref_qlen=agg([r["qlen"] for r in ref_r]))
    return out


report = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
bt = bam_access.open_tumor()
report["tumor"] = profile(bt); bt.close()
bn = bam_access.open_normal()
report["normal"] = profile(bn); bn.close()
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for s in ("tumor", "normal"):
    d = report[s]
    print(f"== {s}: primary={d['primary']} fwd/rev={d['fwd_primary']}/{d['rev_primary']}")
    print("   alt reads:")
    for r in d["alt_table"]:
        print("   ", r)
    print("   alt distinct qnames:", d["alt_distinct_qnames"])
    print("   alt NM:", d["alt_nm"], " alt BQ:", d["alt_bq"], " alt MQ:", d["alt_mapq"],
          " alt end_dist:", d["alt_end_dist"])
    print("   ref NM:", d["ref_nm"], " ref BQ:", d["ref_bq"], " ref MQ:", d["ref_mapq"],
          " ref end_dist:", d["ref_end_dist"], " ref qlen:", d["ref_qlen"])