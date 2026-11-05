import sys, statistics
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS0 = "chr22", 23237703 - 1
ref_ed=[]; alt_ed=[]; lens_ref=[]; lens_alt=[]
with open_tumor() as t:
    for r in t.fetch(CHROM, POS0-400, POS0+400):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        if not (r.reference_start <= POS0 < (r.reference_end or 0)): continue
        idx = POS0 - r.reference_start
        b = r.query_sequence[idx]
        L = r.query_length
        ed = min(idx, L-1-idx)
        if b=="A": alt_ed.append(ed); lens_alt.append(L)
        else: ref_ed.append(ed); lens_ref.append(L)
import random
print("ref read lens:", Counter(lens_ref).most_common(5))
print("alt read lens:", lens_alt)
print("ref end_dist: n", len(ref_ed), "median", statistics.median(ref_ed), "frac<=5:", sum(1 for x in ref_ed if x<=5)/len(ref_ed), "frac<=30:", sum(1 for x in ref_ed if x<=30)/len(ref_ed))
print("alt end_dist sorted:", sorted(alt_ed), "frac<=5:", sum(1 for x in alt_ed if x<=5)/len(alt_ed), "frac<=30:", sum(1 for x in alt_ed if x<=30)/len(alt_ed))
