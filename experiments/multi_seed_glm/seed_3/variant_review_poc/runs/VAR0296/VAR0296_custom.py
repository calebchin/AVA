import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import collections
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 89392027, "T", "A"

def summarize(label, fh):
    alt_end = []
    ref_end = []
    ctx = collections.Counter()
    for read in fh.fetch(CHROM, POS - 1, POS):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        if seq is None or quals is None:
            continue
        blocks = read.get_blocks()
        # find query offset covering POS
        ref_pos = read.reference_start
        qi = 0
        offset = None
        for bs, be in blocks:
            if bs <= POS - 1 < be:
                offset = qi + (POS - 1 - bs)
                break
            qi += be - bs
        if offset is None or offset >= len(seq):
            continue
        base = seq[offset]
        # distance to nearest read end (in query coords)
        d = min(offset, len(seq) - 1 - offset)
        if base == ALT:
            alt_end.append(d)
        elif base == REF:
            ref_end.append(d)
        # 5bp context around the site from ref-aligned reads
        if base != ALT and offset >= 2 and offset + 3 <= len(seq):
            ctx[seq[offset - 2: offset + 3]] += 1
    ref_end.sort()
    n = len(ref_end)
    import statistics
    print(f"[{label}] alt_end_dists={sorted(alt_end)}")
    print(f"[{label}] ref n={n} end_dist median={statistics.median(ref_end) if n else None} "
          f"frac<=5={sum(1 for d in ref_end if d <= 5) / n:.3f} frac<=30={sum(1 for d in ref_end if d <= 30) / n:.3f}")
    print(f"[{label}] top 5bp ref contexts: {ctx.most_common(5)}")

with open_tumor() as t:
    summarize("TUMOR", t)
with open_normal() as n:
    summarize("NORMAL", n)