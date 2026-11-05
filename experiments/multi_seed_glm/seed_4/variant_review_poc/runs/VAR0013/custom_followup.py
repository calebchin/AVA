#!/usr/bin/env python
"""Custom follow-up for VAR0013 chr19:11556735 T>C.

Adds: ref-read NM baseline, per-read window mismatch profile around the locus
(tumor + normal), alt-read read-length/position detail, and neighbor-pileup
non-ref counts in a +/-15bp window.
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0, REF, ALT = "chr19", 11556735 - 1, "T", "C"
WIN = 15

def window_profile(bam, label):
    # per-position non-ref counts and mismatch (NM) of covering reads
    out = {}
    nm_ref_reads, ref_mq = [], []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.query_sequence is None:
                counts["-"] += 1
                continue
            counts[a.query_sequence[pr.query_position].upper()] += 1
        nonref = sum(v for b, v in counts.items() if b not in (REF, "-"))
        out[p + 1] = dict(depth=sum(counts.values()), nonref=nonref,
                          nonref_frac=round(nonref / max(1, sum(counts.values())), 3),
                          bases=dict(counts))
    return out

def read_detail(bam, label):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            base = bq = None
            if q is not None and a.query_sequence is not None:
                base = a.query_sequence[q].upper()
                bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
            # local mismatches within +/-10bp of the alt base on this read
            local_mm = 0
            if nm is not None:
                local_mm = None
            rows.append(dict(sample=label, base=base, bq=bq, mapq=int(a.mapping_quality),
                             rev=bool(a.is_reverse), nm=nm, qlen=qlen, qpos=q,
                             start=a.reference_start + 1, end=a.reference_end,
                             dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                             mate_rev=None,
                             name=a.query_name))
    return rows

report = {}
for opener, label in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    bam = opener()
    win = window_profile(bam, label)
    noisy = {p: v for p, v in win.items() if v["nonref"] > 0}
    rows = read_detail(bam, label)
    alts = [r for r in rows if r["base"] == ALT]
    refs = [r for r in rows if r["base"] == REF]
    report[label] = dict(
        window_nonref={p: v for p, v in sorted(noisy.items())},
        alt_reads=alts,
        ref_nm=dict(n=len(refs),
                    median_nm=st.median([r["nm"] or 0 for r in refs]) if refs else None,
                    nm_hist=dict(collections.Counter(r["nm"] for r in refs))),
        ref_bq_median=st.median([r["bq"] for r in refs if r["bq"] is not None]) if refs else None,
        n_rows=len(rows),
    )
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0013/custom_followup.json", "w") as f:
    json.dump(report, f, indent=2, default=str)
print(json.dumps(report, indent=2, default=str))