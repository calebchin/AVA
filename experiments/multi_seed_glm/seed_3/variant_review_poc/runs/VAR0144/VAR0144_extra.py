import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import collections

POS = 112776482  # 1-based, chrom chr8
POS0 = POS - 1

def fetch(tn):
    f = open_tumor() if tn == 'tumor' else open_normal()
    reads = []
    for r in f.fetch('chr8', POS0 - 150, POS0 + 150):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        reads.append(r)
    f.close()
    return reads

for tn in ('tumor', 'normal'):
    reads = fetch(tn)
    refbase = None
    alt_reads = []

    # consensus over +/-40bp window (first pass, all reads)
    cov = collections.defaultdict(collections.Counter)
    for r in reads:
        seq = r.query_sequence
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if POS0 - 40 <= refpos <= POS0 + 40:
                cov[refpos][seq[qpos]] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in cov.items()}

    indels_near = 0
    mm_per_alt = []
    for r in reads:
        seq = r.query_sequence
        if any((c[0] in (1, 2)) and abs(c[1] - POS0) < 20 for c in (r.cigartuples or [])):
            indels_near += 1
        is_alt = False
        for qpos, refpos, _refbase in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if refpos >= POS0 - 40 and refpos <= POS0 + 40 and qpos is not None and qpos < len(seq):
                pass
            if refpos == POS0 and qpos is not None and qpos < len(seq):
                if seq[qpos] == 'C':
                    mism = []
                    for qp2, rp2, _rb2 in r.get_aligned_pairs(matches_only=True, with_seq=True):
                        if qp2 is not None and 0 <= qp2 < len(seq) and abs(rp2 - refpos) <= 40 and rp2 in consensus and seq[qp2] != consensus[rp2]:
                            mism.append((rp2, seq[qp2], consensus[rp2], qp2))
                    mm_per_alt.append((mism, r.query_name[-6:], seq[max(0, qpos - 1):qpos + 2],
                                       'end_dist', None))
    refseq = ''.join(consensus.get(POS0 + d, 'N') for d in range(-15, 16))
    extra_mm = collections.Counter()
    for entry in mm_per_alt:
        for m in entry[0]:
            extra_mm[(m[0] - POS0, m[1], m[2])] += 1
    print(tn, 'consensus_ref_base=', refbase, 'altC_reads=', len(mm_per_alt),
          'indels_within20bp=', indels_near)
    print('  context -15..+15 (consensus):', refseq, '(site at index 15)')
    print('  extra mismatches near site on alt reads (offset,base_consensus):',
          dict(sorted(extra_mm.items())))