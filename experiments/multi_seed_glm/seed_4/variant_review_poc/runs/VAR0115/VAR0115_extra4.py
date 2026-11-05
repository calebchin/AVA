import sys, json
from collections import Counter
from math import comb
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

VPOS0 = 55767454
VPOS1 = 55767455
stats = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    low_ref = low_alt = hi_ref = hi_alt = 0
    start_le405_ref = start_ge406_ref = start_le405_alt = start_ge406_alt = 0
    first_base_alt = 0
    for col in bam.pileup("chr19", VPOS0, VPOS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != VPOS0: continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            base = aln.query_sequence[qpos].upper()
            mq = aln.mapping_quality
            low = mq <= 27
            if base == "A":
                if low: low_alt += 1
                else: hi_alt += 1
            else:
                if low: low_ref += 1
                else: hi_ref += 1
            s = aln.reference_start
            if base == "A":
                if s >= VPOS1 - 49: start_ge406_alt += 1
                else: start_le405_alt += 1
            else:
                if s >= VPOS1 - 49: start_ge406_ref += 1
                else: start_le405_ref += 1
            if base == "A" and qpos in (0, aln.query_length - 1): first_base_alt += 1
    def fisher(a,b,c,d):
        n = a+b+c+d
        p_ge = 0
        kmax = min(a+b, c+d)  # lowMQ in alt
        for k in range(max(0,(a+b)-(c+d)*0+0), min(a+b, c+d)+1):
            # probability of k lowMQ among alt given margins (one-tail, alt side)
            pass
        # direct one-tail: count table with same margins and low_alt >= a
        r1, r2, c1, c2 = a+b, c+d, a+c, b+d
        p0_sum = 0
        for k in range(max(0, c1-r2), min(c1, r1)+1):
            prob = comb(r1, k)*comb(r2, c1-k)/comb(n, c1)
            if k >= a:
                p_ge += prob
        return p_ge
    p_mq = fisher(low_alt, hi_alt, low_ref, hi_ref)
    print(tag, f"lowMQ(<=27): alt={low_alt} hi_alt={hi_alt} low_ref={low_ref} hi_ref={hi_ref} fisher_one_tail={p_mq:.2e}")
    print(tag, f"alt starts within 49bp window (>=55767406): {start_ge406_alt}/{start_ge406_alt+start_le405_alt}; ref: {start_ge406_ref}/{start_ge406_ref+start_le405_ref}")
    print(tag, f"alt reads with base at read terminus: {first_base_alt}")
    stats[tag] = dict(low_alt=low_alt, hi_alt=hi_alt, low_ref=low_ref, hi_ref=hi_ref,
                      fisher_mq_one_tail=p_mq,
                      alt_late_start=start_ge406_alt, alt_early_start=start_le405_alt,
                      ref_late_start=start_ge406_ref, ref_early_start=start_le405_ref,
                      alt_at_terminus=first_base_alt)
json.dump(stats, open("custom_stats.json","w"), indent=2)
