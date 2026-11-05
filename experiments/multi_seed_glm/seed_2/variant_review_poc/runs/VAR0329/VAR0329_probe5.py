"""Probe 5: low-threshold scan for any non-consensus >=3 reads (±120bp), and NM/mismatch detail."""
import sys, collections, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 116128879
POS0 = POS - 1
HALF = 120

def scan(bam, tag):
    cols = collections.defaultdict(collections.Counter)
    nms = []
    for col in bam.pileup(CHROM, POS0-HALF, POS0+HALF+1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        ref_ok_base = None
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            cols[col.reference_pos][(a.query_sequence[qpos].upper() if qpos is not None else "del")] += 1
    print(f"=== {tag}: positions with >=3 reads non-consensus (max fraction >0.05) ===")
    hits = 0
    for p in sorted(cols):
        c = cols[p]
        tot = sum(c.values())
        if tot < 8:
            continue
        top = c.most_common(1)[0]
        noncons = tot - top[1]
        if noncons >= 3 and (noncons/tot) > 0.05 and (p+1 != POS):
            hits += 1
            print(f"   chr3:{p+1} n={tot} {dict(c)}")
    if hits == 0:
        print("   none outside the variant position")
    return

t = open_tumor(); scan(t, "TUMOR"); t.close()
n = open_normal(); scan(n, "NORMAL"); n.close()
