import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr7', 137907092, 'G', 'A'
pos0 = POS - 1

for name, fh in [('tumor', open_tumor()), ('normal', open_normal())]:
    print(f'===== {name} =====')
    for r in fh.fetch(CHROM, pos0 - 60, pos0 + 60):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_start is None or r.query_sequence is None:
            continue
        # position of variant within read
        qpos = r.query_position if (r.reference_start is not None and pos0 >= r.reference_start and pos0 < r.reference_end) else None
        base = r.query_sequence[qpos] if qpos is not None else None
        is_alt = (base is not None and base.upper() == ALT)
        if not is_alt:
            continue
        # collect other mismatches along aligned query
        mism = []
        qseq = r.query_sequence.upper()
        qual = r.query_qualities
        qal = r.get_aligned_pairs(matches_only=True)
        other_mm = 0
        for qp, rp in qal:
            refbase = r.get_reference_sequence()[rp - r.reference_start].upper()
            qb = qseq[qp]
            if rp == pos0:
                continue
            if qb != refbase:
                other_mm += 1
                mism.append((rp + 1, qb, refbase, qual[qp] if qual else None))
        print(f'alt-read: strand={"-" if r.is_reverse else "+"} BQ@pos={qual[qpos] if qual else None} MQ={r.mapping_quality} '
              f'frag={r.query_name}/{r.is_read1 if r.is_read1 is not None else "?"} start={r.reference_start+1} end={r.reference_end} '
              f'other_mism={other_mm} {mism[:8]}')
    fh.close()

for name, fh in [('normal-window', open_normal())]:
    # count non-ref bases at all positions within +/-30bp in normal
    from collections import Counter
    cnt = Counter()
    depth = Counter()
    for r in fh.fetch(CHROM, pos0 - 30, pos0 + 31):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.query_sequence is None or r.reference_start is None:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if pos0 - 30 <= rp <= pos0 + 30:
                depth[rp] += 1
                ref_map = {pos0: REF}
                if qp < len(r.query_sequence):
                    cnt[(rp, r.query_sequence[qp].upper())] += 1
    fh.close()
    print('===== normal +/-30bp non-ref bases (depth>=20) =====')
    for (rp, b), c in sorted(cnt.items()):
        if rp == pos0:
            continue
        if c >= 3 and depth[rp] >= 20 and b != 'G':
            print(f'pos={rp+1} base={b} count={c} depth={depth[rp]}')
    print('(no output above means no position within +/-30bp has >=3 non-G bases at depth>=20)')