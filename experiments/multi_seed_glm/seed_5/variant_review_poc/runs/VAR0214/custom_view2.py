import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 147250336 - 1
bt = bam_access.open_tumor()

rows = []
for r in bt.fetch(CHROM, POS0 - 10, POS0 + 11):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    qual = r.query_qualities
    seq = r.query_sequence
    rp = r.reference_start
    mism = []
    for off in range(-10, 11):
        p = POS0 + off
        i = p - rp
        if 0 <= i < len(seq) and qual[i] > 0:
            mism.append((off, seq[i], int(qual[i])))
    # build naive consensus from all reads would need two passes; instead collect raw
    rows.append({
        "start": r.reference_start, "strand": "-" if r.is_reverse else "+",
        "mapq": r.mapping_quality, "cigar": r.cigarstring,
        "bases_in_window": mism,
    })

print(json.dumps(rows))