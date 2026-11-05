import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
chrom = "chr14"; pos_m2 = 52812075 - 2
bt = bam_access.open_tumor()
for col in bt.pileup(chrom, pos_m2, pos_m2 + 1, truncate=True, stepper="nofilter", min_baseq=0, min_mapq=0, max_depth=100000):
    if col.reference_pos != pos_m2 - 1: continue
    for pr in col.pileups:
        if pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_unmapped: continue
        if pr.query_position is None: continue
        b = pr.alignment.query_sequence[pr.query_position]
        if b == "T":
            a = pr.alignment
            print(f"{a.query_name[:28]} base@-2={b} BQ={a.query_qualities[pr.query_position]} MAPQ={a.mapping_quality} strand={'+' if not a.is_reverse else '-'} NM={a.get_tag('NM') if a.has_tag('NM') else '?'} start={a.reference_start} cigar={a.cigarstring} len={a.query_length}")
