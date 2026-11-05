import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

chrom, pos0 = "chr5", 132982237 - 1

def majority_ref(fh, p, exclude_qpos_low=True):
    counts = collections.Counter()
    for read in fh.fetch(chrom, p, p + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped: continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos == p:
                counts[read.query_sequence[qpos]] += 1
    if not counts: return None, counts
    maj, n = counts.most_common(1)[0]
    return maj, counts

def scan(fh, name):
    print(f"== {name} window scan (positions where consensus=A and >=2 reads show G) ==")
    flagged = []
    for p in range(pos0 - 30, pos0 + 31):
        maj, counts = majority_ref(fh, p)
        if maj != "A" or counts.get("G", 0) == 0: continue
        low_bq = 0; rev = 0
        for read in fh.fetch(chrom, p, p + 1):
            if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped: continue
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos == p and read.query_sequence[qpos] == "G":
                    if read.query_qualities[qpos] < 20: low_bq += 1
                    if read.is_reverse: rev += 1
        if counts["G"] >= 2:
            flagged.append((p + 1, maj, dict(counts), low_bq, rev))
    for f in flagged:
        print(f"   pos {f[0]}: consensus {f[1]}, counts {f[2]}, G-with-BQ<20: {f[3]}, G-on-reverse: {f[4]}")
    print(f"   total flagged positions (consensus A, >=2 G): {len(flagged)}")

with open_tumor() as t:
    scan(t, "TUMOR")
with open_normal() as n:
    scan(n, "NORMAL")
