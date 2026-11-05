import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr10", 37507930  # 1-based
pos0 = POS - 1

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    print(f"=== {name} ===")
    counts = {}
    bam = opener()
    for r in bam.fetch(CHROM, pos0, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        pairs = dict((refp, qp) for qp, refp in r.get_aligned_pairs())
        if pos0 not in pairs or pairs[pos0] is None:
            counts["indel_or_span"] = counts.get("indel_or_span", 0) + 1
            continue
        qp = pairs[pos0]
        b = r.query_sequence[qp]
        counts[b] = counts.get(b, 0) + 1
        if b == "T":
            off_left = qp - r.query_alignment_start
            span = r.query_alignment_end - r.query_alignment_start
            print(f"ALT read {r.query_name}: strand={'+' if not r.is_reverse else '-'} "
                  f"ref_start={r.reference_start} mapq={r.mapping_quality} bq={r.query_qualities[qp]} "
                  f"nm={r.get_tag('NM') if r.has_tag('NM') else '?'} querylen={r.query_length} "
                  f"aln_span={span} dist_left={off_left} dist_right={span-1-off_left} "
                  f"cigar={r.cigarstring}")
    print("counts:", counts)
    bam.close()