#!/usr/bin/env python
"""Detail check: the tumor alt read with an extra apparent mismatch at -8;
column base counts at offsets -12..+4 in tumor; attempts to read the embedded
reference sequence from the BAM header/CRAM if available."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 22253328
POS0 = POS1 - 1
TARGET = "K00139:315:HKKFGBBXX:5:1116:22152:21762"

bam = bam_access.open_tumor()
# column counts across -12..+4
cols = {}
for col in bam.pileup(CHROM, POS0 - 12, POS0 + 5, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
    c = Counter()
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if pr.query_position is not None and a.query_sequence is not None:
            c[a.query_sequence[pr.query_position].upper()] += 1
    cols[col.reference_pos] = c
print("column counts (offset: counts):")
for p in sorted(cols):
    print(f"  {p-POS0:+d}: {dict(cols[p].most_common(3))}")

print("\ntarget read detail:")
for a in bam.fetch(CHROM, POS0 - 12, POS0 + 5):
    if a.query_name != TARGET or a.is_secondary or a.is_supplementary:
        continue
    print("  cigar:", a.cigarstring, "ref_start:", a.reference_start, "ref_end:", a.reference_end,
          "rev:", a.is_reverse, "NM:", a.get_tag("NM") if a.has_tag("NM") else None,
          "MQ:", a.mapping_quality, "mate_start:", a.next_reference_start)
    try:
        refseq = a.get_reference_sequence(CHROM, POS0 - 12, POS0 + 5)
        print("  embedded reference seq:", refseq)
    except Exception as e:
        print("  no embedded reference:", type(e).__name__, e)
    pairs = a.get_aligned_pairs()
    for r, q in pairs:
        if r is not None and POS0 - 12 <= r <= POS0 + 4:
            b = a.query_sequence[q].upper() if q is not None else "-"
            bq = a.query_qualities[q] if q is not None else -1
            print(f"    off={r-POS0:+d} base={b} bq={bq}")
try:
    print("header SQ count:", bam.nreferences)
except Exception:
    pass
bam.close()