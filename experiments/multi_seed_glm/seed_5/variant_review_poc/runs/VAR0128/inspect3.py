import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr10", 115405496
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    win = collections.defaultdict(collections.Counter)
    bq_lt20 = collections.Counter()
    for p in fh.pileup(chrom, pos-16, pos+15, stepper="nofilter", min_base_quality=0):
        r = p.reference_pos + 1
        for pr in p.pileups:
            a = pr.alignment
            if a.is_unmapped or a.is_duplicate: continue
            qpos = pr.query_position
            if qpos is None: continue
            b = a.query_sequence[qpos]
            bq = a.query_qualities[qpos]
            win[r][b] += 1
            if bq < 25: bq_lt20[r] += 1
    print(f"=== {name} ===")
    for r in sorted(win):
        c = win[r]
        tot = sum(c.values())
        other = {b:n for b,n in c.items() if n/tot > 0.02}
        if r == pos:
            print(f"  SITE {r}: {dict(c)} tot={tot}")
        elif len(other) > 1:
            print(f"  noisy {r}: {dict(other)} tot={tot} bq<25={bq_lt20[r]}")
    fh.close()
