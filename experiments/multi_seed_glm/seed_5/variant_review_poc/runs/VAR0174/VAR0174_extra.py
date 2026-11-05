#!/usr/bin/env python
"""Supplementary read-level views for VAR0174 chr8:95423640 C>T.
Derived views (my own additions, run against a copy of bam_access):
  - ref-read NM comparison (is NM med 3.5 on alt reads high for this site?)
  - read1/read2 split + mate info for alt reads (PC artifact check)
  - base position offset in read for alt vs ref reads
  - ref-read base-quality distribution (is BQ=11 common at this site?)
  - tumor + normal ref-read mismatches: any low-BQ 'T' noise alleles near the site
  - adjacent-pileup context (homopolymer / context check +-3bp)
  - alt-read mate MQ / mate flags
Output written to my own working dir only.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 95423640
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0174/extra_views.json"

def agg(v):
    v = [x for x in v if x is not None]
    if not v: return dict(n=0)
    return dict(n=len(v), mean=round(float(st.mean(v)),2), median=float(st.median(v)),
                min=float(min(v)), max=float(max(v)))

def scan(bam, label):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            qpos = pr.query_position
            rec = dict(name=a.query_name, base=None, bq=None, qpos=None, qlen=None,
                       rev=a.is_reverse, mq=a.mapping_quality, nm=None,
                       r1=a.is_read1, sc_end=a.cigarstring is None)
            try: rec["nm"] = int(a.get_tag("NM"))
            except KeyError: pass
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                if a.query_qualities is not None: rec["bq"] = int(a.query_qualities[qpos])
                rec["qpos"] = qpos
                rec["qlen"] = a.query_length or len(a.query_sequence)
            # softclip totals
            sc = sum(l for op,l in (a.cigartuples or []) if op==4)
            rec["softclip"] = sc
            # mate info
            rec["mate_mq"] = a.mate_mapq if hasattr(a, "mate_mapq") else None
            reads.append(rec)
    return reads

def context(bam, label, start0, end0):
    """Return pileup consensus bases + BQs for POS0-3 .. POS0+3."""
    cols = {}
    for col in bam.pileup(CHROM, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if start0 <= p < end0:
            b, q = [], []
            for pr in col.pileups:
                if pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate: continue
                if pr.query_position is None or pr.alignment.query_sequence is None: continue
                qpos = pr.query_position
                if pr.alignment.query_qualities is not None:
                    bq = int(pr.alignment.query_qualities[qpos])
                    if bq < 20: continue
                else:
                    bq = None
                b.append(pr.alignment.query_sequence[qpos].upper()); q.append(bq)
            cols[p-start0] = dict(pos=p+1, counts={c: b.count(c) for c in set(b)},
                                  bqs=agg(q), highQ_consensus=(max(b, key=b.count) if len(b)>=10 else None))
    return [cols[k] for k in sorted(cols)] if cols else []

report = {}
for label, op in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = op()
    rs = scan(bam, label)
    alt_rs = [r for r in rs if r["base"]=="T"]
    ref_rs = [r for r in rs if r["base"]=="C"]
    oth = [r for r in rs if r["base"] not in ("C","T")]
    ctx = context(bam, label, POS0-4, POS0+5)
    # ref read offset distribution
    rep = dict(
        label=label,
        reads_at_site=len(rs),
        alt_reads=[dict(name=r["name"], rev=r["rev"], r1=r["r1"], mq=r["mq"], mate_mq=r["mate_mq"],
                         bq=r["bq"], qpos=r["qpos"], qlen=r["qlen"], nm=r["nm"], softclip=r["softclip"])
                   for r in alt_rs],
        ref_nm_agg=agg([r["nm"] for r in ref_rs]),
        alt_bq_lt20_frac = round(len([r for r in alt_rs if r["bq"] is not None and r["bq"]<20])/max(1,len(alt_rs)),3),
        ref_bq_hist={k: len([r for r in ref_rs if r["bq"]==k]) for k in sorted({r["bq"] for r in ref_rs if r["bq"] is not None})},
        ref_qpos_agg=agg([r["qpos"] for r in ref_rs]),
        alt_qpos_agg=agg([r["qpos"] for r in alt_rs]),
        ref_readlen_agg=agg([r["qlen"] for r in ref_rs]),
        alt_r1=sorted([r["r1"] for r in alt_rs]),
        ref_fwd=sorted([r["rev"] for r in ref_rs]),
        lowBQ_T_refs=[dict(name=r["name"], bq=r["bq"], mq=r["mq"], nm=r["nm"], rev=r["rev"], qpos=r["qpos"], qlen=r["qlen"])
                      for r in ref_rs if r["bq"] is not None and r["bq"]<12],
        nonCT_bases=[dict(name=r["name"], base=r["base"], bq=r["bq"]) for r in oth],
        context=ctx,
    )
    report[label] = rep
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
# compact print
for label in ("tumor","normal"):
    r = report[label]
    print(f"== {label.upper()} reads={r['reads_at_site']} alt(T)={len(r['alt_reads'])}")
    for a in r["alt_reads"]:
        print("  ALT", a)
    print("  refNM:", r["ref_nm_agg"])
    print("  refBQ hist:", r["ref_bq_hist"])
    print("  refQpos:", r["ref_qpos_agg"], " altQpos:", r["alt_qpos_agg"], " readlen:", r["ref_readlen_agg"])
    print("  lowBQ<12 C refs:", len(r["lowBQ_T_refs"]))
    print("  nonCT ref reads:", r["nonCT_bases"])
    print("  ctx:", [(c["pos"], c["highQ_consensus"], c["counts"]) for c in r["context"]])
print("saved ->", OUT)