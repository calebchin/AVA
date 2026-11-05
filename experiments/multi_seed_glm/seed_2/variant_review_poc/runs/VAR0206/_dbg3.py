import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 95717648
bt = bam_access.open_tumor()
sp = [a for a in bt.fetch("chr4", POS0-250, POS0+250) if (a.reference_start or 0) <= POS0 < (a.reference_end or 0)]
a = sp[0]
print(a.query_name, a.reference_start, a.reference_end)
aps = a.get_aligned_pairs()
print("len pairs:", len(aps))
rps = [p[0] for p in aps]
print("rp range:", min(rps), max(rps))
print("POS0 in rps:", POS0 in rps)
print("near:", [p for p in aps if (p[0] or 0) > POS0-6 and (p[0] or 0) < POS0+6])
