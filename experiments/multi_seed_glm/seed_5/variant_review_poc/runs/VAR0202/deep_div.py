import sys, json, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr19', 14419592
REF_G, ALT_T = 'G', 'T'

def refbq_of(pos):
    return None

def fetch_reads(fh):
    return list(fh.fetch(CHROM, POS - 1, POS))

def pileup_counts(fh, tag):
    reads = fetch_reads(fh)
    out = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        refpos = r.reference_start  # 0-based
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp + 1 == POS:
                qpos = qp
                break
        if qpos is None:
            continue
        base = r.query_sequence[qpos]
        bq = r.query_qualities[qpos]
        end_dist = min(qpos, len(r.query_sequence) - 1 - qpos)
        out.append(dict(name=r.query_name, strand='+' if not r.is_reverse else '-',
                        start=r.reference_start + 1, end=r.reference_end,
                        rlen=len(r.query_sequence), base=base, bq=bq,
                        end_dist=end_dist, cigar=r.cigarstring,
                        nm=r.get_tag('NM') if r.has_tag('NM') else None,
                        mapq=r.mapping_quality))
    print(f'== {tag}: {len(out)} reads spanning {POS}')
    for d in sorted(out, key=lambda x: (x['base'] != ALT_T, x['strand'], x['end_dist'])):
        print(' ', d)
    return out

tum = pileup_counts(open_tumor(), 'TUMOR')
nrm = pileup_counts(open_normal(), 'NORMAL')

# Mismatch context: for the reads supporting alt (forward), count errors across read
print('\n== per-read mismatch profiles (tumor alt reads) ==')
tumor_fh = open_tumor()
for r in tumor_fh.fetch(CHROM, POS - 1, POS):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    pairs = r.get_aligned_pairs(matches_only=True)
    mism = [(rp + 1, r.query_sequence[qp], r.query_qualities[qp])
            for (qp, rp) in pairs
            if r.query_sequence[qp] != 'N' and rp is not None]
    has_alt = any(b == 'T' and p == POS for p, b, q in mism)
    if has_alt:
        # reference base from pileup consensus isn't directly available; just print errors with bq
        mismatches = [(p, b, q) for p, b, q in mism if q is not None and q <= 20]
        print(r.query_name, 'strand', '+' if not r.is_reverse else '-', 'start', r.reference_start + 1,
              'end', r.reference_end, 'qlen', len(r.query_sequence), ' cigar', r.cigarstring)
        print('   mism/lowq positions:', mismatches[:30])

# Distribution of base at pos vs end_dist for forward reads to look for end-error gradient
print('\n== base@pos by strand and end_dist (tumor) ==')
agg = collections.defaultdict(collections.Counter)
for d in tum:
    agg[(d['strand'], min(d['end_dist'], 40))][d['base']] += 1
for k in sorted(agg):
    print(k, dict(agg[k]))

# Read-end positional clustering of alt-supporting reads
alt_ends = [d['end'] for d in tum if d['base'] == ALT_T]
print('\nalt read ends (end_dist<=30):', collections.Counter(alt_ends))
ref_fwd_ends = [d['end'] for d in tum if d['base'] != ALT_T and d['strand'] == '+']
print('ref forward read ends:', sorted(ref_fwd_ends))