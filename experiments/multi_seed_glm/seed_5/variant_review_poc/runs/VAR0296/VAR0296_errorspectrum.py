#!/usr/bin/env python
"""Window error spectrum + stats for VAR0296."""
import sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
from scipy.stats import fisher_exact, binomtest

CHROM, POS0 = "chr1", 89392027 - 1
REF, ALT = "T", "A"
WIN = 100

def cols_majority(bam):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        qb = Counter(); qn = Counter()
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            qb[b] += 1
        cols[col.reference_pos] = qb.most_common(1)[0][0] if qb else None
    return cols

results = {}
for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    proxy = cols_majority(bam)  # built on this bam itself
    errs = Counter(); err_bq = []
    total_bases = 0
    mism_at_site = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        refb = proxy.get(p)
        if refb is None: continue
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities else None
            total_bases += 1
            if b != refb:
                key = (refb, b)
                errs[key] += 1
                err_bq.append(bq)
                if p == POS0:
                    mism_at_site.append((refb, b, bq))
    print(f"== {label}: window +-100, obs bases={total_bases}")
    for k, v in errs.most_common():
        print(f"   {k[0]}>{k[1]}: {v}")
    # T>A at window cols
    t_count = sum(1 for pos, qb in ((p, proxy[p]) for p in range(POS0-WIN, POS0+WIN+1)) if False)
    ta_err = sum(v for (r, a_), v in errs.items() if r == REF and a_ == ALT)
    # count of T columns and total T observations
    t_obs = 0
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        if p == POS0: continue
        qb = Counter()
        # quick recount of ref-base observations
    # simpler: iterate pileup again counting times majority base == T
    t_obs = 0
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0: continue
        if proxy.get(p) == REF:
            t_obs += len([1 for pr in col.pileups if pr.query_position is not None])
    print(f"   T>A errors at OTHER T columns in window: {ta_err} over {t_obs} T-observations")
    print(f"   mismatch BQs: {sorted([b for b in err_bq if b is not None])}")
    results[label] = dict(ta_err=ta_err, t_obs=t_obs)
    bam.close()

# Fisher: site-level alt vs other T>A error rate tumor vs normal
t = results["TUMOR"]; n = results["NORMAL"]
table = [[t["ta_err"], t["t_obs"]], [n["ta_err"], n["t_obs"]]]
print("Fisher tumor-vs-normal T>A window:", fisher_exact(table))

# binomial: 8/8 alt reads end_dist<=30 vs ref baseline 0.570 ; <=10 vs 0.198 (tumor)
print("binom <=30 (n=8, p=.57):", binomtest(8, 8, 0.57, alternative='greater').pvalue)
print("binom <=10 (n=8, p=.198):", binomtest(6, 8, 0.198, alternative='greater').pvalue)
print("binom <=5  (n=8, p=.072):", binomtest(2, 8, 0.072, alternative='greater').pvalue)