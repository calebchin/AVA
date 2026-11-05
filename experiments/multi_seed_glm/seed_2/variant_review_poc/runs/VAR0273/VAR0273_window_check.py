import sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr22", 23237703 - 1
W = 40  # +/- window bp

def scan(handle, label):
    mismatch_pos = defaultdict(int)      # offset -> count of non-ref bases among reads overlapping site
    alt_support = defaultdict(int)       # pos -> alt 'A' count in window
    aln_reads = []
    for r in handle.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qual = r.query_qualities
        refstart = r.reference_start
        for i, b in enumerate(seq):
            if b in ("A", "C", "G", "T") and b != "N":
                refpos = refstart + i
                if abs(refpos - POS0) <= W and qual is not None and qual[i] >= 30:
                    if b != "N":
                        # count non-reference-support mismatches relative to consensus later; here record any 'A' (our alt)
                        if b == "A":
                            alt_support[refpos - POS0] += 1
        # overlap of our site
        if r.reference_start <= POS0 < r.reference_end:
            # base at site
            idx = POS0 - r.reference_start
            if idx < len(seq):
                aln_reads.append((seq[idx], (qual[idx] if qual is not None else None), r.is_reverse, r.query_name))
    print(f"--- {label} ---")
    print("reads at site:", len(aln_reads), "counts:", {b: sum(1 for x in aln_reads if x[0] == b) for b in "ACGT"})
    for off in sorted(alt_support):
        if alt_support[off] >= 2 and off != 0:
            print(f"window alt-A support at offset {off:+d}: {alt_support[off]}")
    nearby = {k: v for k, v in alt_support.items() if k != 0 and v >= 1}
    print("offsets with any A (qual>=30):", sorted(nearby.items()))

with open_tumor() as t:
    scan(t, "TUMOR")
with open_normal() as n:
    scan(n, "NORMAL")
