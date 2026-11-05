#!/usr/bin/env python
"""Follow-up: check background allele counts at neighboring sites 23941262 (-12)
and 23941329 (+54) in tumor and normal, to interpret the mismatch co-occurrence
pattern in VAR0019's alt reads."""
import sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

SITES = {"23941262(-12)": 23941261, "23941275(site)": 23941274, "23941329(+54)": 23941328}

def counts(handle, label):
    print("=" * 60)
    print(label)
    reads = [r for r in handle.fetch("chr22", 23941174, 23941429)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    for name, pos0 in SITES.items():
        c = collections.Counter()
        for r in reads:
            for qpos, rpos in r.get_aligned_pairs():
                if rpos == pos0:
                    if qpos is None:
                        c["del/skip"] += 1
                    else:
                        c[r.query_sequence[qpos].upper()] += 1
                    break
            else:
                c["not-covered"] += 1
        tot = sum(v for k, v in c.items() if k not in ("not-covered",))
        print(f"  {name}: {dict(c)}  covered_n={tot}")

    # also, MQ0 breakdown among ALL primary reads (not just alt)
    mq = collections.Counter()
    region_base_err = collections.Counter()
    for r in reads:
        mq[r.mapping_quality] += 1
        if r.mapping_quality == 0:
            region_base_err["mq0"] += 1
    print(f"  MQ histogram (region 23941175-23941429): {dict(sorted(mq.items()))}")

for h, lab in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    try:
        counts(h, lab)
    finally:
        h.close()