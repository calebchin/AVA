"""Debug: manually walk one tumor read's alignment vs MD/CIGAR."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr17", 40294636
t = open_tumor()
count = 0
for read in t.fetch(CHROM, POS - 11, POS + 10):
    if read.is_secondary or read.is_supplementary:
        continue
    nm = read.get_tag("NM") if read.has_tag("NM") else None
    md = read.get_tag("MD") if read.has_tag("MD") else None
    seq = read.query_sequence
    pairs = read.get_aligned_pairs(matches_only=True)
    inwin = [(q, r) for q, r in pairs if r is not None and POS - 10 <= r + 1 <= POS + 10]
    print("read", read.query_name, "start1=", read.reference_start + 1, "end1=", read.reference_end,
          "strand", "-" if read.is_reverse else "+", "NM", nm, "MD", md, "cigar", read.cigarstring, "qlen", read.query_length)
    print("  pairs_in_window(first 25):", inwin[:25])
    # show bases at window positions
    qdict = dict(inwin)
    shown = []
    for p1 in range(POS - 10, POS + 11):
        q = qdict.get(p1 - 1)
        shown.append(f"{p1}:{seq[q] if q is not None else '-'}")
    print("  bases 40294626..40294646:", " ".join(shown))
    count += 1
    if count >= 3:
        break
t.close()