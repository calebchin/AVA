"""Custom context view for VAR0070: pileup counts across a +/-6bp window around
chr12:78194764, in both tumor and normal, to test for an off-by-one call or a
neighboring real variant with shared signal. Read-only; uses shared bam_access."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM = "chr12"
POS = 78194764  # 1-based
WIN = 6

def window_pileup(handle, label):
    start = POS - 1 - WIN          # 0-based window start
    end = POS - 1 + WIN + 1        # exclusive end
    counts = {p: Counter() for p in range(POS - WIN, POS + WIN + 1)}
    for read in handle.fetch(CHROM, start, end):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        for qpos, refpos in read.get_aligned_pairs(matches_only=True):
            if refpos is None or qpos is None:
                continue
            p1 = refpos + 1  # 1-based
            if p1 in counts:
                base = read.query_sequence[qpos]
                counts[p1][base] += 1
    print(f"--- {label} ---")
    for p in sorted(counts):
        c = counts[p]
        tot = sum(c.values())
        marker = " <== candidate" if p == POS else ""
        bases = " ".join(f"{b}:{n}" for b, n in c.most_common())
        print(f"{CHROM}:{p} depth={tot} {bases}{marker}")

for open_fn, label in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    with open_fn() as fh:
        window_pileup(fh, label)