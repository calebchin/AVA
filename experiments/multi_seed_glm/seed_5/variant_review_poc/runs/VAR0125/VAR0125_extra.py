#!/usr/bin/env python
"""Supplemental read-level checks for VAR0125 (modified copy, no verdict).

Adds to the base extractor:
  - NM distribution of REF reads (background mismatch burden baseline)
  - read names / mate coordinates / insert sizes for ALT reads (fragment identity)
  - pileup context +/-40bp: counts of any non-ref non-C>T bases per position
  - ref read NM at MAPQ60 specifically
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 155025114 - 1  # chr6
REF, ALT = "C", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0125/evidence.json"

def nm(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

report = {}

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # --- full pileup at the locus, unrestricted filtering
    rows = []
    for col in bam.pileup("chr6", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
            rows.append(dict(
                qname=a.query_name, base=base,
                mapq=int(a.mapping_quality), rev=a.is_reverse,
                dup=a.is_duplicate, sec=a.is_secondary or a.is_supplementary,
                nm=nm(a), ref_start=int(a.reference_start),
                mate_start=(None if a.next_reference_start < 0 else int(a.next_reference_start)),
                tlen=int(a.template_length), pair=a.is_proper_pair))
    prim = [r for r in rows if not r["dup"] and not r["sec"] and r["base"] in ("A", "C", "G", "T")]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]
    # --- context window
    ctx = []
    for col in bam.pileup("chr6", POS0 - 40, POS0 + 41, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0:
            continue
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None or a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            b = a.query_sequence[qpos].upper()
            if b in "ACGT":
                counts[b] = counts.get(b, 0) + 1
        other = {b: c for b, c in counts.items() if c / max(1, sum(counts.values())) >= 0.10 and b != counts and counts.get(REF) or b != REF}
        # simpler: non-reference fraction
        tot = sum(counts.values())
        nonref = tot - counts.get(REF, 0)
        ctx.append(dict(pos=p + 1, depth=tot, refc=counts.get(REF, 0),
                        nonref=nonref, frac=round(nonref / tot, 3) if tot else None,
                        alt_T=counts.get("T", 0), counts=counts))
    report[sample] = dict(
        alt_reads=[
            dict(qname=r["qname"], mapq=r["mapq"], rev=r["rev"], nm=r["nm"],
                 ref_start=r["ref_start"], mate_start=r["mate_start"], tlen=r["tlen"],
                 proper_pair=r["pair"])
            for r in alt_r],
        ref_nm=st.mean([r["nm"] for r in ref_r if r["nm"] is not None]) if ref_r else None,
        ref_nm_median=st.median([r["nm"] for r in ref_r if r["nm"] is not None]) if ref_r else None,
        ref_nm_at_mq60=[r["nm"] for r in ref_r if r["nm"] is not None and r["mapq"] >= 60],
        ref_mapq_min=min(r["mapq"] for r in ref_r) if ref_r else None,
        n_ref=len(ref_r),
        context_nonref_hotspots=[c for c in ctx if c["frac"] is not None and c["frac"] > 0.04],
        context_summary=dict(n_pos=len(ctx), max_frac=max([c["frac"] for c in ctx if c["frac"] is not None], default=None),
                             max_pos=max(ctx, key=lambda c: (c["frac"] or 0))["pos"] if ctx else None),
        )
    bam.close()

json.dump(report, open(OUT, "w"), indent=2)
print(json.dumps({s: {k: v for k, v in d.items() if k != "context_nonref_hotspots"} for s, d in report.items()}, indent=2)[:4000])
for s, d in report.items():
    print(f"--- {s}: hotspots>4%: ", d["context_nonref_hotspots"])
if "tumor" in report:
    mq60 = report["tumor"]["ref_nm_at_mq60"]
    print("tumor ref reads MQ>=60: n=%d NM dist=%s" % (len(mq60), sorted(mq60)))