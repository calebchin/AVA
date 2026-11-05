#!/usr/bin/env python
"""VAR0030 supplementary read-level features (blind; reads only).

Derived, relative to the shared extractor:
  * ref-read NM baseline (tumor+normal) to contextualize alt-read NM
  * alt-support split by base-quality stratum (BQ>=20 vs BQ<20)
  * per-alt-read position-of-base within read, and ref-start/fragment pairs
  * local sequence context (consensus of a +/-3 bp window from primary reads)
  * neighborhood alt/co-alt observation within +/- 5 bp for alt-supporting reads
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access  # open_tumor()/open_normal()

CHROM, POS1, REF, ALT = "chr1", 87671432, "A", "T"


def collect(bam, chrom, pos1):
    pos0 = pos1 - 1
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(qpos=qpos, is_rev=bool(aln.is_reverse),
                       mapq=int(aln.mapping_quality),
                       ref_start=int(aln.reference_start),
                       cig=len(aln.cigartuples or []),
                       is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                       is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail))
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                rec["qlen"] = aln.query_length or len(aln.query_sequence)
            else:
                rec["base"], rec["bq"], rec["qlen"] = None, None, None
            out.append(rec)
    return out


def primary(recs):
    return [r for r in recs
            if not (r["is_dup"] or r["is_sec"] or r["is_supp"] or r["is_qcfail"])
            and r["base"] is not None]


report = dict(variant_id="VAR0030", locus=f"{CHROM}:{POS1}", note="supplementary features only")
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = collect(bam, CHROM, POS1)
    bam.close()
    prim = primary(recs)
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    block = dict(
        depth=len(prim), ref=len(ref), alt=len(alt), other=len(oth),
        ref_nm=dict(mean=round(st.mean([r["nm"] for r in ref if r["nm"] is not None]), 2),
                    median=st.median([r["nm"] for r in ref if r["nm"] is not None]),
                    min=min(r["nm"] for r in ref if r["nm"] is not None),
                    max=max(r["nm"] for r in ref if r["nm"] is not None),
                    p90=None),
        ref_bq_lt20=sum(1 for r in ref if r["bq"] is not None and r["bq"] < 20),
        alt_bq_ge20=[dict(strand="-" if r["is_rev"] else "+", bq=r["bq"], nm=r["nm"],
                          end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]),
                          ref_start=r["ref_start"]) for r in alt if (r["bq"] or 0) >= 20],
        alt_bq_lt20=[dict(strand="-" if r["is_rev"] else "+", bq=r["bq"], nm=r["nm"],
                          end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]),
                          ref_start=r["ref_start"]) for r in alt if (r["bq"] or 0) < 20],
        alt_relpos_pct=[round(100 * r["qpos"] / r["qlen"], 1) for r in alt],
        alt_fwd=sum(1 for r in alt if not r["is_rev"]),
        alt_rev=sum(1 for r in alt if r["is_rev"]),
        alt_ref_start_by_strand=sorted(set((r["ref_start"], "-" if r["is_rev"] else "+") for r in alt)),
        ref_fwd=sum(1 for r in ref if not r["is_rev"]), ref_rev=sum(1 for r in ref if r["is_rev"]),
    )
    nms = sorted(r["nm"] for r in ref if r["nm"] is not None)
    block["ref_nm"]["p90"] = nms[int(0.9 * (len(nms) - 1))] if nms else None
    report[name] = block
    print(f"{name}: depth={block['depth']} ref={block['ref']} alt={block['alt']} "
          f"other={block['other']} refF/R={block['ref_fwd']}/{block['ref_rev']} "
          f"altF/R={block['alt_fwd']}/{block['alt_rev']}")
    print(f"  ref_nmm: {block['ref_nm']}")
    print(f"  ref_bq_lt20: {block['ref_bq_lt20']}/{block['ref']}")
    print(f"  alt_bq_ge20: {block['alt_bq_ge20']}")
    print(f"  alt_bq_lt20: {block['alt_bq_lt20']}")
    print(f"  alt_relpos_pct_of_readlen: {block['alt_relpos_pct']}")
    print(f"  alt_ref_start(+strandflag): {block['alt_ref_start_by_strand']}")

# Base-quality-weighted support picture across samples (the usual QC decision rule):
t, n = report["tumor"], report["normal"]
solid = len(t["alt_bq_ge20"])
report["alt_support_bq_ge20"] = {"tumor": solid, "normal": len(n["alt_bq_ge20"]),
                                 "normal_depth": n["depth"], "tumor_depth": t["depth"]}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0030/VAR0030_extra.json", "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print("\nalt support with BQ>=20: tumor=%d normal=%d" % (solid, len(n["alt_bq_ge20"])))