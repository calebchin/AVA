"""VAR0013: context probe — adjacent bases on alt reads + pileup at 11556734/11556736"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

CHROM = "chr19"
LOCI = [11556734, 11556735, 11556736]

fh = open_tumor()
# bases at 11556734 and 11556736 for each read covering
print("--- TUMOR read bases at 11556734 / 11556735 / 11556736 ---")
for r in fh.fetch(CHROM, 11556733, 11556737):
    if r.is_secondary or r.is_supplementary:
        continue
    pairs = dict((refp, qpos) for qpos, refp in r.get_aligned_pairs() if refp is not None and qpos is not None)
    bases = []
    for P in LOCI:
        i = P - 1
        if i in pairs:
            b = r.query_sequence[pairs[i]]
            q = r.query_qualities[pairs[i]]
            bases.append(f"{P}:{b}({q})")
        else:
            bases.append(f"{P}:del")
    print(f"{r.query_name} str={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} {' '.join(bases)}")
fh.close()

for label, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    for P in [11556734, 11556736]:
        c = Counter()
        for r in fh.fetch(CHROM, P - 1, P):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            for qpos, refp in r.get_aligned_pairs():
                if refp == P - 1 and qpos is not None:
                    c[(r.query_sequence[qpos], r.query_qualities[qpos] >= 20)] += 1
                    break
        print(f"{label} {CHROM}:{P} counts={dict(c)}")
    fh.close()