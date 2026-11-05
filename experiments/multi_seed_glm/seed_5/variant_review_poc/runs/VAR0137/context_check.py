import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr15", 66390384  # 0-based
WIN = 15

def scan(handle, name):
    per_pos = collections.defaultdict(lambda: collections.Counter())
    for p in handle.pileup(CHROM, POS-WIN, POS+WIN+1, truncate=False, stepper="nofilter"):
        rp = p.reference_pos
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip: 
                per_pos[rp]["del"] += 1; continue
            per_pos[rp][pr.alignment.query_sequence[pr.query_position]] += 1
    print(f"--- {name} ---")
    for rp in sorted(per_pos):
        c = per_pos[rp]
        tot = sum(v for k,v in c.items())
        nonref = {k:v for k,v in c.items() if k not in ("del",)}
        print(rp-POS+1+1, dict(c), "tot", tot)

t = open_tumor(); scan(t, "TUMOR")
n = open_normal(); scan(n, "NORMAL")
t.close(); n.close()
