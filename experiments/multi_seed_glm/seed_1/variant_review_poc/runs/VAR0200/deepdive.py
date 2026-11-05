"""Deep-dive for VAR0200 chr1:159049177 T>C. Custom view: per-read detail, mate/overlap
checks, flanking mismatch context. Uses bam_access helper only."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS1 = "chr1", 159049177
POS0 = POS1 - 1
REF, ALT = "T", "C"

def summarize(bam, label):
    print(f"=== {label} ===")
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            base = bq = None
            if qp is not None and a.query_sequence is not None:
                base = a.query_sequence[qp].upper()
                bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            print(f"{label} base={base} bq={bq} mapq={a.mapping_quality} strand={'R' if a.is_reverse else 'F'} "
                  f"start={a.reference_start+1} end={a.reference_end} name={a.query_name} "
                  f"flag={a.flag} mate={a.next_reference_start+1 if a.next_reference_start>=0 else '-'} "
                  f"dup={a.is_duplicate} sec={a.is_secondary} supp={a.is_supplementary} "
                  f"NM={list(a.get_tags(with_value_type=False))}")

summarize(open_tumor(), "T")
summarize(open_normal(), "N")

# Check whether the two same-start alt reads are mates/overlap; fetch their mate records
print("=== mate lookup for tumor alt reads sharing start 159049108 ===")
bam = open_tumor()
names = []
for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                      max_depth=1000000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is not None and a.query_sequence[qp].upper() == ALT:
            names.append(a.query_name)
print("alt read names:", names)
for nm in names:
    for rec in bam.fetch(CHROM, POS0, POS0+1):
        if rec.query_name == nm:
            print(f"name={nm} strand={'R' if rec.is_reverse else 'F'} start={rec.reference_start+1} "
                  f"mate_start={rec.next_reference_start+1 if rec.next_reference_start>=0 else '-'} "
                  f"read1={rec.is_read1} seq@pos={'?',}")