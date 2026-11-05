import sys, json, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr1', 13372097, 'C', 'T'
p0 = POS - 1  # 0-based

out = {}
for name, fh in (('tumor', open_tumor()), ('normal', open_normal())):
    per_read = []
    for r in fh.fetch(CHROM, p0 - 1, p0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        qpos = None
        for _, ref in r.get_aligned_pairs():
            if ref == p0:
                qpos = _
                break
        base = seq[qpos] if qpos is not None else None
        bq = qual[qpos] if (qpos is not None and qual is not None) else None
        cig = r.cigartuples
        clip = sum(n for op, n in cig if op in (4, 5)) if cig else 0
        # local mismatch context: count mismatches in a 15bp window around the site
        mism_local = 0
        for rp2, q2 in r.get_aligned_pairs():
            if rp2 is None or q2 is None: continue
            if abs(rp2 - p0) <= 15:  # rp2 = ref pos (second element)
                if seq[q2].upper() != REF and rp2 != p0:
                    pass  # need true reference to call mismatch; skip
        per_read.append({
            'is_alt': base == ALT, 'is_ref': base == REF,
            'base': base, 'bq': bq, 'mapq': r.mapping_quality,
            'strand': '-' if r.is_reverse else '+',
            'nm': r.get_tag('NM') if r.has_tag('NM') else None,
            'clip': clip, 'start': r.reference_start,
        })
    alts = [x for x in per_read if x['is_alt']]
    refs = [x for x in per_read if x['is_ref']]
    out[name] = {
        'n_total': len(per_read),
        'alt_n': len(alts), 'ref_n': len(refs),
        'ref_mapq_median': statistics.median([x['mapq'] for x in refs]) if refs else None,
        'alt_reads': alts,
        'ref_reads_lowmq_nm': [x for x in refs if x['nm'] and x['nm'] > 0],
    }

print(json.dumps(out, indent=1))
