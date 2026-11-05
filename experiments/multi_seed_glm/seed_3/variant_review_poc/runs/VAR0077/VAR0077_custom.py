import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from collections import Counter, defaultdict
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr9', 133438313, 'A', 'C'
p0 = POS - 1

for name, opener in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
    bam = opener()
    pileup = defaultdict(Counter)
    for r in bam.fetch(CHROM, p0 - 150, p0 + 150):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            pileup[rpos][r.query_sequence[qpos]] += 1
    site = pileup[p0]
    print(f'== {name} ==  site bases: {dict(site)}')
    for rpos in sorted(pileup):
        if rpos == p0: continue
        c = pileup[rpos]
        tot = sum(c.values())
        main_b, main_n = c.most_common(1)[0]
        nonmain = tot - main_n
        if nonmain > 2:
            print(f'  pos {CHROM}:{rpos+1} tot={tot} {dict(c)}')
    bam.close()
