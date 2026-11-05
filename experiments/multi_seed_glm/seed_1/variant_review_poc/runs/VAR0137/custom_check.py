import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam, collections

pos = 66390385
win = 60  # +/- around pos

for name, opener in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
    bam = opener()
    per_pos = collections.defaultdict(collections.Counter)
    depth = collections.Counter()
    for col in bam.pileup(chrom_str := None, pos-1-win, pos+win, truncate=False) if False else bam.pileup('chr15', pos-1-win, pos+win, truncate=False):
        refpos = col.reference_pos + 1
        if not (pos - win <= refpos <= pos + win):
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            depth[refpos] += 1
            if r.alignment.is_duplicate or r.alignment.is_secondary or r.alignment.is_supplementary:
                continue
            q = r.alignment.query_sequence[r.query_position] if r.query_position is not None else None
            if q:
                per_pos[refpos][q] += 1
    # report positions with an alternate (non-majority) base count >=3
    print(f"== {name} window chr15:{pos-win}-{pos+win}")
    for p in sorted(per_pos):
        c = per_pos[p]
        total = sum(c.values())
        top, n = c.most_common(1)[0]
        for base, cnt in c.items():
            if base != top and cnt >= 3:
                print(f"  pos {p} total={total} top={top}:{n} other {base}:{cnt} (frac {cnt/total:.3f})")
    print("done")
    bam.close()
