import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS0 = "chr22", 23237703 - 1
cnt = Counter(); alt_names=set(); ref_names=set()
with open_tumor() as t:
    for r in t.fetch(CHROM, POS0-40, POS0+41):
        cnt["fetched"]+=1
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            cnt["filtered"]+=1; continue
        if r.reference_start <= POS0 < (r.reference_end or 0):
            idx = POS0 - r.reference_start
            b = r.query_sequence[idx] if r.query_sequence and idx < len(r.query_sequence) else None
            cnt[f"base_{b}"]+=1
            if b=="A": alt_names.add(r.query_name)
            elif b=="G": ref_names.add(r.query_name)
print(dict(cnt)); print("alt_names:",len(alt_names),"ref_names:",len(ref_names))
print(list(alt_names)[:5], list(ref_names)[:3])
