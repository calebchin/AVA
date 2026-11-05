#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0053 adjudication.

Changes vs the shared script (extra features only; original features untouched):
  1. record which END the variant base is nearest (5'/3') for each alt read
  2. BQ-vs-end-distance context: for reads at the site, tabulate BQ as a
     function of distance from the 3' end, separately for ref and alt bases,
     to see whether alt reads' low BQ is a general quality fall-off pattern
     or specific to the alt base call
  3. background T error rate at this position among high/mid-quality reads
  4. per-read cycle (qpos) for alt reads
Runs only inside the VAR0053 run directory; prints JSON to stdout + file.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 31034174, "C", "T"
POS0 = POS1 - 1

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                rows.append(dict(skip=True))
                continue
            seq = aln.query_sequence
            quals = aln.query_qualities
            qlen = aln.query_length or len(seq)
            base = seq[qpos].upper()
            bq = int(quals[qpos]) if quals is not None else None
            d5 = qpos
            d3 = qlen - 1 - qpos
            rows.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen,
                d5=d5, d3=d3, nearest_end=("3" if d3 <= d5 else "5"),
                d_nearest=min(d3, d5),
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail)))
    prim = [r for r in rows if not r.get("skip") and not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])]
    return prim

def summarize(name, prim):
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    out = dict(sample=name, n_prim=len(prim), n_ref=len(ref), n_alt=len(alt))
    # quality-falloff curve: mean/min BQ by distance-from-nearest-end bucket, ref reads
    buckets = {}
    for r in ref:
        b = "<=10" if r["d_nearest"] <= 10 else ("11-20" if r["d_nearest"] <= 20 else ("21-30" if r["d_nearest"] <= 30 else ">30"))
        buckets.setdefault(b, []).append(r["bq"])
    out["ref_bq_by_enddist_bucket"] = {
        b: dict(n=len(v), mean=round(st.mean(v), 1),
                median=st.median(v), min=min(v), max=max(v),
                pct_bq_lt20=round(sum(1 for x in v if x < 20) / len(v), 3))
        for b, v in sorted(buckets.items())}
    # ref reads restricted to the same end-dist window as the alt reads (21-30, forward)
    win = [r for r in ref if 21 <= r["d_nearest"] <= 30 and not r["is_rev"]]
    out["ref_fwd_enddist_21_30"] = dict(
        n=len(win),
        bq_mean=round(st.mean([r["bq"] for r in win]), 1) if win else None,
        bq_median=st.median([r["bq"] for r in win]) if win else None,
        bq_min=min([r["bq"] for r in win]) if win else None,
        n_bq_lt20=sum(1 for r in win if r["bq"] < 20) if win else None,
        n_T=sum(1 for r in win if r["base"] == "T"))
    # alt read detail
    out["alt_detail"] = [dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], qpos=r["qpos"],
                              qlen=r["qlen"], d5=r["d5"], d3=r["d3"],
                              nearest_end=r["nearest_end"], d_nearest=r["d_nearest"],
                              mapq=r["mapq"]) for r in alt]
    # background T error at this position
    out["T_among_ref_quality_band"] = {
        "bq_ge30": dict(n=sum(1 for r in ref if r["bq"] >= 30),
                        n_T=sum(1 for r in ref if r["bq"] >= 30 and r["base"] == "T")),
        "bq_20_29": dict(n=sum(1 for r in ref if 20 <= r["bq"] < 30),
                         n_T=sum(1 for r in ref if 20 <= r["bq"] < 30 and r["base"] == "T")),
        "bq_lt20": dict(n=sum(1 for r in ref if r["bq"] < 20),
                        n_T=sum(1 for r in ref if r["bq"] < 20 and r["base"] == "T")),
    }
    # alt reads: does BQ of alt base sit in the local quality trend of the same read?
    return out

report = dict(variant_id="VAR0053", extra="modified extractor: end-distance/BQ-window context")
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    report[name] = summarize(name, collect(bam))
    bam.close()

print(json.dumps(report, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0053/extra_features.json", "w") as fh:
    json.dump(report, fh, indent=2)