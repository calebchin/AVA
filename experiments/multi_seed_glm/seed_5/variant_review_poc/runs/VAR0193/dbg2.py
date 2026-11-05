import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor
pos0 = 105325196
f = open_tumor()
n, maxend, minstart, covering = 0, 0, 10**12, 0
for r in f.fetch("chr10", pos0-45, pos0+46):
    n += 1
    maxend = max(maxend, r.reference_end)
    minstart = min(minstart, r.reference_start)
    if r.reference_start <= pos0 < r.reference_end:
        covering += 1
    if n <= 6:
        cig = r.cigarstring
        print(n, r.reference_start, r.reference_end, (cig[:40] if cig else None))
f.close()
print("total", n, "covering pos0:", covering, "minstart", minstart, "maxend", maxend)
