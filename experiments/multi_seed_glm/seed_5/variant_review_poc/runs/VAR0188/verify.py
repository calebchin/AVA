#!/usr/bin/env python
"""Verify the A-count discrepancy at chr19:21756072 and characterize A-supporting reads."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS0 = "chr19", 21756071
bam = bam_access.open_tumor()
outs = []
for trial in range(2):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rows.append(dict(base=(aln.query_sequence[qpos].upper() if qpos is not None else None),
                             rev=aln.is_reverse, dup=aln.is_duplicate,
                             sec=aln.is_secondary, supp=aln.is_supplementary,
                             qcfail=aln.is_qcfail, name=aln.query_name,
                             flag=aln.flag, mate=aln.next_reference_start,
                             start=int(aln.reference_start)))
    bases = [r for r in rows if r["base"] is not None and not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])]
    a = [r for r in bases if r["base"] == "A"]
    print(f"trial {trial}: primary-called={len(bases)} A-count={len(a)} A_fwd={sum(1 for r in a if not r['rev'])} A_rev={sum(1 for r in a if r['rev'])}")
    if trial == 1:
        for r in a:
            print("  A-read:", r)
bam.close()

# also: mates of the 6 alt reads -- do their mates (other end of fragment) show A too?
bam = bam_access.open_tumor()
alt_starts = {21756023, 21756030, 21756040, 21756041}
mate_positions = [21755486, 21755618, 21755734, 21755649, 21755749, 21755784]
for m in sorted(set(mate_positions)):
    cnt = 0
    seen = 0
    for col in bam.pileup(CHROM, m, m + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0):
        if col.reference_pos != m:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if aln.reference_start in alt_starts and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary):
                seen += 1
                if b == "A":
                    cnt += 1
    print(f"mate pos {m+1}: alts-from-{sorted(alt_starts)} reads seen={seen} with A={cnt}")
bam.close()