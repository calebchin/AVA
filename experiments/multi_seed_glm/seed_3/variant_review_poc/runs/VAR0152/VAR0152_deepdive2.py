#!/usr/bin/env python
"""Custom deep-dive #2 for VAR0152: consume pileup iterator immediately per column."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr17", 17903637

def run(label, opener):
    bam = opener()
    print("=" * 30, label, "=" * 30)
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            base = aln.get_forward_sequence()[pr.query_position].upper()
            bq = aln.query_qualities[pr.query_position]
            rows.append((base, bq, aln))
    print(f"  n_rows={len(rows)}")
    for base, bq, aln in rows:
        if base != "G":
            continue
        refpos = aln.get_reference_positions(full_length=False)
        obsseq = aln.get_forward_sequence()
        qual = aln.query_qualities
        cig = aln.cigartuples
        mism = []
        for q in range(len(obsseq)):
            if q >= len(refpos):
                continue
            if obsseq[q].upper() != bam.get_reference_sequence(CHROM, refpos[q] + 1, refpos[q] + 2).upper():
                mism.append((refpos[q], obsseq[q].upper(), qual[q]))
        nm = aln.get_tag("NM") if aln.has_tag("NM") else "?"
        print(f"  G-read start={aln.reference_start} end={aln.reference_end} "
              f"strand={'F' if aln.is_forward else 'R'} read2={aln.is_read2} "
              f"mapq={aln.mapping_quality} bq_site={bq} nm={nm} "
              f"cigar={aln.cigarstring} name={aln.query_name}")
        print(f"     mismatches(ref0,obs,bq): {mism}")
    bam.close()

run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)
