import sys, json, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr5', 156283619, 'T', 'A'

def survey(handle):
    nm_ref, nm_alt = [], []
    pile = {'T': 0, 'A': 0, 'C': 0, 'G': 0, 'N': 0}
    per_read_alt_pos = []
    bq_alt = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        nm = r.get_tag('NM') if r.has_tag('NM') else None
        seq = r.query_sequence
        qs = r.query_qualities
        # position of POS in this read
        pos0 = POS - 1
        base = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == pos0:
                base = seq[qp].upper()
                break
        if base is None:
            continue
        pile[base if base in pile else 'N'] += 1
        if base == ALT and nm is not None:
            nm_alt.append(nm)
            per_read_alt_pos.append((qp, r.infer_query_length()))
            if qs is not None:
                bq_alt.append(qs[qp])
        elif base == REF and nm is not None:
            nm_ref.append(nm)
    out = {
        'base_pileup': pile,
        'n_ref': len(nm_ref), 'n_alt': len(nm_alt),
        'nm_ref_median': statistics.median(nm_ref) if nm_ref else None,
        'nm_ref_counts': {},
        'nm_alt_median': statistics.median(nm_alt) if nm_alt else None,
        'alt_frac_positions': sorted(round(p / l, 3) for p, l in per_read_alt_pos if l) if per_read_alt_pos else [],
    }
    from collections import Counter
    out['nm_ref_counts'] = dict(sorted(Counter(nm_ref).items()))
    out['nm_alt_counts'] = dict(sorted(Counter(nm_alt).items()))
    return out

res = {}
with open_tumor() as t:
    res['tumor'] = survey(t)
with open_normal() as n:
    res['normal'] = survey(n)
print(json.dumps(res, indent=1))