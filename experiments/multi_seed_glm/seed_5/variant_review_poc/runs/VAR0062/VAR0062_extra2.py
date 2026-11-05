import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
CHROM, POS0, ALT = "chr14", 28800268 - 1, "T"
bam = bam_access.open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    rows = []
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.query_sequence is None: continue
        b = a.query_sequence[pr.query_position].upper()
        if b != ALT: continue
        rows.append({"qname": a.query_name, "flag": a.flag, "is_read1": a.is_read1, "is_read2": a.is_read2,
                     "start": a.reference_start, "end": a.reference_end, "strand": "-" if a.is_reverse else "+",
                     "bq": int(a.query_qualities[pr.query_position]), "mapq": a.mapping_quality, "mate_start": a.next_reference_start})
    for r in rows: print(r)
bam.close()
