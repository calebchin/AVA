import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 241193888
bt = bam_access.open_tumor()
reads = list(bt.fetch("chr2", POS0, POS0+1))
print("fetched:", len(reads))
n_hit = 0
for a in reads:
    if a.is_secondary or a.is_supplementary:
        continue
    pairs = dict((rp, q) for rp, q in a.get_aligned_pairs(matches_only=True) if rp == POS0)
    if POS0 in pairs:
        n_hit += 1
        q = pairs[POS0]
        b = a.query_sequence[q].upper() if (a.query_sequence and q is not None) else "NA"
        print(a.query_name, "qpos", q, "base", b, "rev", a.is_reverse, "start", a.reference_start, "cigar", a.cigarstring)
print("hits:", n_hit)
bt.close()
