#!/usr/bin/env python
"""Custom extra features for VAR0092 (local copy run, workdir-only).

Adds: ref-read NM background; per-alt-read local BQ context (alt base vs the
median BQ of its +/-5bp neighborhood) to see if BQ=11 is locus-local or a
low-quality read tail; mismatch positions/types of alt reads; alt-base cycle
position; and the fraction of low-BQ bases among ref reads at this site
(same-position BQ distribution of ref G calls).
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 108864493, "G", "T"
POS0 = POS1 - 1
out = {}

def context_feats(bam, tag, out):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr)
    ref_rows, alt_rows = [], []
    for pr in reads:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        b = aln.query_sequence[qpos].upper()
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        quals = list(aln.query_qualities) if aln.query_qualities is not None else None
        seq = aln.query_sequence
        row = dict(rev=aln.is_reverse, mapq=int(aln.mapping_quality), nm=nm,
                   qlen=aln.query_length or len(seq), qpos=qpos, base=b)
        if quals:
            row["bq"] = int(quals[qpos])
            lo, hi = max(0, qpos - 5), min(len(quals), qpos + 6)
            nb = [int(q) for i, q in enumerate(quals) if lo <= i < hi and i != qpos]
            row["nbq_med"] = float(st.median(nb)) if nb else None
            row["qs_lo"] = sum(1 for q in quals if q < 20)
            lowfrac = sum(1 for q in quals if q < 20) / len(quals)
            row["low_frac"] = round(lowfrac, 3)
        rows = alt_rows if b == ALT else (ref_rows if b == REF else None)
        if rows is not None:
            rows.append(row)

    # ref-read NM background
    nms = [r["nm"] for r in ref_rows if r["nm"] is not None]
    # ref reads with low-BQ base at this exact site
    ref_bq = [r["bq"] for r in ref_rows if r.get("bq") is not None]
    ref_low_bq_here = sum(1 for q in ref_bq if q < 20)
    # min gap to read end among ref reads (context)
    out[tag] = dict(
        ref_n=dict(n=len(ref_rows), min_bq=min(ref_bq) if ref_bq else None,
                   bq_med=float(st.median(ref_bq)) if ref_bq else None,
                   bq_lt20_here=ref_low_bq_here),
        ref_NM=dict(n=len(nms), mean=round(float(st.mean(nms)), 2) if nms else None,
                    median=st.median(nms) if nms else None,
                    max=max(nms) if nms else None,
                    ge3=sum(1 for x in nms if x >= 3)),
        alt_detail=[dict(rev=r["rev"], mapq=r["mapq"], nm=r["nm"], qpos=r["qpos"],
                         qlen=r["qlen"], bq=r.get("bq"), nbq_med=r.get("nbq_med"),
                         qs_low=r.get("qs_lo"), low_frac=r.get("low_frac"),
                     frac_from_5p=round((r["qpos"] + 1) / r["qlen"], 3),
                     frac_from_3p=round((r["qlen"] - r["qpos"]) / r["qlen"], 3))
                    for r in alt_rows],
        alt_NM_vs_ref=None,
    )
    if nms:
        med = st.median(nms)
        out[tag]["alt_NM_vs_ref"] = dict(ref_NM_median=med,
            alt_NM_above_ref_median=sum(1 for r in alt_rows if r["nm"] is not None and r["nm"] > med))

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    context_feats(bam, tag, out)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0092/custom_features.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))