"""Inspect the extra G-supporting tumor read at start 115906965 for VAR0279."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor

POS0 = 115906967
rows = []
for read in open_tumor().fetch("chr12", POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    if read.reference_start != 115906964:  # 1-based start 115906965
        continue
    b = None
    pair = None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == POS0:
            pair = (qpos, rpos)
            b = read.query_sequence[qpos]
    rows.append({"qname": read.query_name, "cigar": read.cigarstring,
                 "reference_start": read.reference_start + 1,
                 "base_at_site": b, "via_aligned_pairs": pair,
                 "bq": (read.query_qualities[pair[0]] if pair else None),
                 "mapq": read.mapping_quality, "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                 "reverse": read.is_reverse, "mate": read.next_reference_start + 1,
                 "naive_base": read.query_sequence[POS0 - read.reference_start] if 0 <= POS0 - read.reference_start < len(read.query_sequence) else None})

print(json.dumps(rows, indent=2))