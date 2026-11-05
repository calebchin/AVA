import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
chrom, pos1 = "chr14", 52812075
pos0 = pos1 - 1

bt = bam_access.open_tumor()
print("reads with non-C at locus, plus their +/-4bp neighborhood:")
for col in bt.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter", min_baseq=0, min_mapq=0, max_depth=100000):
    if col.reference_pos != pos0: continue
    for pr in col.pileups:
        if pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_unmapped: continue
        if pr.query_position is None:
            print("  [del/skip read]", pr.alignment.query_name, pr.alignment.cigarstring)
            continue
        b = pr.alignment.query_sequence[pr.query_position]
        if b == "C": continue
        a = pr.alignment
        nb = []
        for off in range(-4, 5):
            qp = pr.query_position + off
            c = a.query_sequence[qp] if 0 <= qp < a.query_length else "?"
            nb.append(c)
        print(f"  {a.query_name[:25]} base={b} BQ={a.query_qualities[pr.query_position]} MAPQ={a.mapping_quality} strand={'+' if not a.is_reverse else '-'} "
              f"enddist={min(pr.query_position, a.query_length-1-pr.query_position)} NM={a.get_tag('NM') if a.has_tag('NM') else '?'} start={a.reference_start} nbr={ ''.join(nb) } cigar={a.cigarstring} len={a.query_length}")
