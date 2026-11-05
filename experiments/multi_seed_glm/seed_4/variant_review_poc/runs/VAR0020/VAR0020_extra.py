#!/usr/bin/env python
"""VAR0020 custom features: ref-vs-alt baselines read directly from the BAMs.
Compares the 11 alt reads against all ref reads at the same locus (NM, end
distance, base quality) and inspects the neighboring pileup for a co-occurring
mismatch pattern (localized damage vs isolated clean base change)."""
import os, sys, statistics as st, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0020")
import bam_access  # noqa: E402

CHROM, POS1 = "chr17", 79215474
POS0 = POS1 - 1

def summarize(vals, label):
    vals = sorted(vals)
    n = len(vals)
    print(f"{label}: n={n} mean={st.mean(vals):.2f} med={st.median(vals):.2f} "
          f"min={vals[0]} max={vals[-1]} "
          f"dist={ {v: vals.count(v) for v in dict.fromkeys(vals)} if n<=60 else 'many' }")

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"===== {tag} =====")
    ref_bq, ref_nm, ref_end = [], [], []
    ref_read_pos = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        forpread = col.pileups
        for pu in forpread:
            aln = pu.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pu.is_del or pu.is_refskip:
                continue
            if aln.query_sequence is None or pu.query_position is None:
                continue
            rlen = aln.query_alignment_end - aln.query_alignment_start  # aligned length approx
            qlen = len(aln.query_sequence)
            d_left = pu.query_position
            d_right = qlen - 1 - pu.query_position
            d = min(d_left, d_right)
            ref_end.append(d)
            ref_read_pos.append((aln.query_sequence[pu.query_position],
                                 aln.query_qualities[pu.query_position] if aln.query_qualities else None))
            ref_nm.append(aln.get_tag("NM") if aln.has_tag("NM") else None)
    nm_ok = [v for v in ref_nm if v is not None]
    bq_ok = [b for (base, b) in ref_read_pos if b is not None]
    summarize(nm_ok, "ref NM")
    summarize(bq_ok, "ref BQ")
    summarize(ref_end, "ref end-dist")
    # neighborhood: -5..+5 bases, per-base composition (any co-occurring damage?)
    for dp in range(POS0 - 5, POS0 + 6):
        bases = {}
        for col in bam.pileup(CHROM, dp, dp + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != dp:
                continue
            for pu in col.pileups:
                aln = pu.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                if pu.is_del or pu.is_refskip or pu.query_position is None:
                    continue
                base = aln.query_sequence[pu.query_position]
                bases[base] = bases.get(base, 0) + 1
        marker = " <-- locus" if dp == POS0 else ""
        print(f"  pos {CHROM}:{dp+1}: {bases}{marker}")
    bam.close()