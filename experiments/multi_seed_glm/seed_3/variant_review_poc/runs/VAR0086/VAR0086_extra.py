import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr4', 68154364, 'C', 'T'
p0 = POS - 1  # 0-based


def run(name, opener):
    f = opener()
    counts = collections.defaultdict(collections.Counter)
    alt_profiles = []
    for r in f.fetch(CHROM, p0 - 60, p0 + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.mapping_quality < 20:
            continue
        seq = r.query_sequence if r.query_sequence else ''
        q = r.query_qualities
        pairs_matches = [(qp, rp) for qp, rp in r.get_aligned_pairs(matches_only=True)]
        base_at = None
        for qp, rp in pairs_matches:
            if rp == p0:
                base_at = seq[qp]
                if q is not None:
                    counts_bq = q[qp]
            else:
                if p0 - 25 <= rp < p0 + 25:
                    counts[rp][seq[qp]] += 1
        if base_at == ALT:
            mismatch_offsets = []
            for ap in r.get_aligned_pairs():
                qp, rp = ap
                if qp is not None and rp is not None:
                    if seq[qp] != ALT and rp != p0:
                        pass
            # mismatches: aligned pairs where both defined but query base differs from ref at that column
            # we don't have ref sequence; use NM offset trick: count mismatch-like pairs via paired comparisons is
            # not possible w/o ref, so instead report NM tag and any aligned-pair that is a 'non-match' region
            alt_profiles.append({
                'start': r.reference_start,
                'strand': '-' if r.is_reverse else '+',
                'bq': q[[qp for qp, rp in pairs_matches if rp == p0][0]],
                'mapq': r.mapping_quality,
                'nm': r.get_tag('NM') if r.has_tag('NM') else None,
                'tlen': r.template_length,
                'mate_same_locus': None,
                'read_len': len(seq),
            })
    f.close()
    return counts, alt_profiles


for name, opener in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
    counts, prof = run(name, opener)
    print(f'===== {name} neighbor pileup (offset from locus; bases with freq>4% shown all) =====')
    for rp in sorted(counts):
        c = counts[rp]
        tot = sum(c.values())
        flagged = {b: n for b, n in c.items() if n / tot > 0.04}
        other = {b: n for b, n in c.items() if n / tot <= 0.04}
        s = f'off={rp - p0:+d} tot={tot} '
        s += ' '.join(f'{b}:{n}({n / tot:.2f})' for b, n in sorted(flagged.items(), key=lambda x: -x[1]))
        if other:
            s += f' other={other}'
        if abs(rp - p0) <= 5 or any(b not in ('A', 'C', 'G', 'T') for b in other):
            s += '  <-- near-locus/nonACGT'
        print(s)
    print(f'===== {name} alt-read profiles =====')
    for d in prof:
        print(d)

# also: ref-read 'T' error rate at locus in normal (any T among ref calls would show in pileup) is covered above.