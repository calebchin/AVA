import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr19', 14419592
tumor = open_tumor()

alt_names = ['23228:44300', '39009', '42120', '39061', '21165', '17473', '11654']

# 1. All mismatches (any BQ) for the BQ32 alt read
for r in tumor.fetch(CHROM, POS - 1, POS):
    if r.query_name.endswith('23228:44300') and not r.is_reverse:
        pairs = r.get_aligned_pairs(matches_only=True)
        mism = [(rp + 1, r.query_sequence[qp], r.query_qualities[qp])
                for (qp, rp) in pairs if r.query_sequence[qp] != 'N' and rp is not None
                and r.query_sequence[qp] != 'G' and r.query_qualities[qp] >= 0]
        print('BQ32 alt read mismatches (ref=G assumed):', mism)
        print('  tail quals:', list(r.query_qualities)[-12:])

# 2. Mate corroboration: for each alt-supporting read, check mates overlapping the locus
print('\n== mate corroboration ==')
for r in tumor.fetch(CHROM, POS - 1, POS):
    if any(n in r.query_name for n in alt_names):
        try:
            mate = tumor.mate(r)
        except (ValueError, OSError) as e:
            print(r.query_name[-5:], 'start', r.reference_start + 1, 'mate: unavailable', e)
            continue
        mstart, mend = mate.reference_start + 1, mate.reference_end
        overlaps = mstart <= POS <= mend and mate.reference_end is not None
        mb = None; mbq = None
        if overlaps and not mate.is_unmapped:
            for qp, rp in mate.get_aligned_pairs(matches_only=True):
                if rp + 1 == POS:
                    mb = mate.query_sequence[qp]; mbq = mate.query_qualities[qp]
                    break
        print(r.query_name[-5:], 'read start', r.reference_start + 1, 'strand', '+' if not r.is_reverse else '-',
              '| mate start', mstart, 'end', mend, 'strand', '+' if not mate.is_reverse else '-',
              'overlap', overlaps, 'matebase@pos', mb, 'bq', mbq)

# 3. Aggregate: among TUMOR forward reads with the locus within 10bp of an end at BQ<=15,
#    what do they call at the locus? vs reverse reads (which never see it at their end here)
print('\n== tumor: base at locus for reads by bq & end_dist ==')
agg = collections.defaultdict(collections.Counter)
for d_reads in [tumor.fetch(CHROM, POS - 1, POS)]:
    for r in d_reads:
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp + 1 == POS:
                qpos = qp
                break
        else:
            continue
        bq = r.query_qualities[qpos]
        edist = min(qpos, len(r.query_sequence) - 1 - qpos)
        key = ('fwd' if not r.is_reverse else 'rev', 'bq<=15' if bq <= 15 else 'bq>15',
               'end<=10' if edist <= 10 else 'interior')
        agg[key][r.query_sequence[qpos]] += 1
for k in sorted(agg):
    print(k, dict(agg[k]))

# 4. Context bases around the locus from reads (consensus of high-bq, interior reads)
print('\n== consensus ref sequence context (high-BQ interior reads, tumor) ==')
cols = collections.defaultdict(collections.Counter)
for r in tumor.fetch(CHROM, POS - 20, POS + 20):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp is not None and POS - 8 <= rp + 1 <= POS + 8:
            bq = r.query_qualities[qp]
            if bq >= 30:
                cols[rp + 1][r.query_sequence[qp]] += 1
for p in sorted(cols):
    print(p, dict(cols[p]))