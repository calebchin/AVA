import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr12', 55114997  # 1-based
W = 15  # window around pos

for name, opener in (('tumor', open_tumor), ('normal', open_normal)):
    af = opener()
    base_counts = {}
    per_read = []
    for r in af.fetch(CHROM, POS-1-W, POS-1+W+1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # collect A/C/G/T counts within window using pairs
        for (qpos, rpos) in r.get_aligned_pairs(matches_only=True):
            if rpos is None or not (POS-1-W <= rpos <= POS-1+W):
                continue
            b = seq[qpos].upper()
            bv = qual[qpos] if qual else None
            base_counts[b] = base_counts.get(b, 0) + 1
            if bv is not None and bv < 20:
                per_read.append((name, b, rpos-(POS-1), bv, r.mapping_quality, r.get_tag('NM') if r.has_tag('NM') else None))
    print(name, 'window base counts(-15..+15):', base_counts)
    for x in per_read[:20]:
        print('  lowBQ base:', x)
    af.close()
