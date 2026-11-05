#!/usr/bin/env python
"""Custom view for VAR0256 (my modified extractor copy): control analysis.

Changes vs the shared extractor:
  - computes the SAME end_dist / read-length / strand stats for REF reads
    (not just alt reads), as a control for whether "9/9 alt within 30bp of
    read end" is unusual or just a property of coverage at this locus
  - tabulates per-cycle quality of the alt base among alt reads
Reads only the two alignment files via bam_access. No labels, no VAFs, no filters.
"""
import os, sys, statistics as st, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0 = "chr7", 157746350 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                       is_dup=bool(aln.is_duplicate),
                       is_sec=bool(aln.is_secondary or aln.is_supplementary),
                       end_dist=None, base=None, bq=None, qlen=None,
                       nm=None, softclip=0)
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                rec["qlen"] = qlen
                rec["end_dist"] = min(qpos, qlen - 1 - qpos)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            if aln.cigartuples:
                rec["softclip"] = sum(l for op, l in aln.cigartuples if op == 4)
            out.append(rec)
    return out

def summarize(recs, base_filter):
    sel = [r for r in recs if r["base"] == base_filter]
    if not sel:
        return {}
    ed = [r["end_dist"] for r in sel if r["end_dist"] is not None]
    return dict(
        n=len(sel),
        rev=sum(r["is_rev"] for r in sel),
        end_dist_median=(st.median(ed) if ed else None),
        end_dist_max=(max(ed) if ed else None),
        frac_within_10=sum(e <= 10 for e in ed) / len(ed),
        frac_within_30=sum(e <= 30 for e in ed) / len(ed),
        bq_median=(st.median([r["bq"] for r in sel if r["bq"] is not None])
                   if any(r["bq"] is not None for r in sel) else None),
        qlen_median=(st.median([r["qlen"] for r in sel if r["qlen"] is not None])
                     if any(r["qlen"] is not None for r in sel) else None),
        nm_median=(st.median([r["nm"] for r in sel if r["nm"] is not None])
                   if any(r["nm"] is not None for r in sel) else None),
    )

report = {}
for name, opener in [("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)]:
    bam = opener()
    recs = collect(bam)
    bam.close()
    bases = {}
    for b in ("A", "C", "G", "T"):
        s = summarize(recs, b)
        if s:
            bases[b] = s
    report[name] = dict(
        total=len(recs),
        dup=sum(r["is_dup"] for r in recs),
        sec_supp=sum(r["is_sec"] for r in recs),
        qlen_all_median=(st.median([r["qlen"] for r in recs if r["qlen"] is not None])
                         if any(r["qlen"] is not None for r in recs) else None),
        per_base=bases,
    )

print(json.dumps(report, indent=2))