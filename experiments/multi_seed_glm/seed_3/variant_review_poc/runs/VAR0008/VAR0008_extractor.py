import sys, json
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr5', 132982237, 'A', 'G'
out = {}
for name, openf in (('tumor', open_tumor), ('normal', open_normal)):
    bam = openf()
    rows = []
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if r.is_reverse:
            pos_in_ref = POS - 1 - r.reference_start
        else:
            pos_in_ref = POS - 1 - r.reference_start
        # index into query with cigar
        refp = r.reference_start
        qi = None
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):  # M/=/X
                if refp <= POS - 1 < refp + ln:
                    qi = (POS - 1 - refp) + (0)
                    break
                refp += ln
            elif op in (1,):  # I
                pass
            elif op == 4 or op == 5 or op == 2 or op == 3:
                pass
        if qi is None or qi >= len(seq):
            rows.append(dict(base='NA', bq=-1, strand='-' if r.is_reverse else '+', mapq=r.mapping_quality,
                             end_dist=min(POS - r.reference_end, POS - 1 - r.reference_start), start=r.reference_start))
            continue
        rows.append(dict(base=seq[qi], bq=int(qual[qi]), strand='-' if r.is_reverse else '+',
                         mapq=r.mapping_quality, end_dist=min(r.query_alignment_end - 1 - qi, qi), start=r.reference_start))
    bam.close()
    from collections import Counter
    cbq = Counter(x['bq'] for x in rows)
    lowq_reads = [(x['base'], x['bq'], x['strand'], x['end_dist']) for x in rows if x['bq'] <= 20]
    alt_bq_reads = [(x['base'], x['bq'], x['strand'], x['end_dist'], x['mapq']) for x in rows if x['base'] == ALT]
    other = Counter(x['base'] for x in rows if x['base'] not in ('A', 'G', 'C', 'T'))
    out[name] = dict(n=len(rows), bq_hist_low=dict((b, c) for b, c in cbq.items() if b <= 30),
                     reads_bq_le20=lowq_reads, alt_reads=alt_bq_reads, non_acgt=dict(other))
    print(name, 'n_reads=', len(rows))
    print('  alt(G) reads:', alt_bq_reads)
    print('  reads with baseq<=20 (base,bq,strand,end_dist):', lowq_reads)
    print('  lowbq hist (<=30):', out[name]['bq_hist_low'])

with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0008/custom_check.json', 'w') as f:
    json.dump(out, f, indent=1)