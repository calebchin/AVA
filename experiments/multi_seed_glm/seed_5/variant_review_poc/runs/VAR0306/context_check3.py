import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr15"
POS0 = 29835374

def prof(handle, label):
    base = collections.defaultdict(collections.Counter)
    for r in handle.fetch(CHROM, POS0-200, POS0+200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        seq = r.query_sequence
        for rp, qpos in r.get_aligned_pairs():
            if qpos is None or rp is None: continue
            if POS0-200 <= rp <= POS0+200:
                base[rp][seq[qpos]] += 1
    print(f"== {label}")
    for rp in range(POS0-6, POS0+7):
        c = base[rp]
        tot = sum(c.values())
        print(f"  pos {rp+1}: depth={tot} bases={dict(c)}")

with open_tumor() as t, open_normal() as n:
    prof(t, "TUMOR"); prof(n, "NORMAL")
