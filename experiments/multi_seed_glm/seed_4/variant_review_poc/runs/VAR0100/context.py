import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import statistics
from collections import Counter, defaultdict
from bam_access import open_tumor, open_normal

POS = 4764292
TGT = POS - 1


def base_at(r):
    for q, p in r.get_aligned_pairs(matches_only=False):
        if p == TGT and q is not None:
            return q
    return None


def main():
    f = open_tumor()
    reads = [r for r in f.fetch('chr16', TGT, TGT + 1) if not r.is_secondary and not r.is_supplementary]
    ends = Counter()
    q_lens = []
    frags = Counter()
    alt_frag_ends = []
    for r in reads:
        b = base_at(r)
        q = r.reference_start + r.query_alignment_length  # 0-based first base AFTER alignment end
        ends[q] += 1
        q_lens.append(r.query_length)
        frags[(r.reference_start, q, r.mapping_quality)] += 1
        if b == 'G':
            alt_frag_ends.append((r.reference_start + 1, q, r.mapping_quality, r.query_qualities[b] if b else None))
    print('read end positions (0-based next-base) top:', ends.most_common(12))
    print('alt read fragment ends:', alt_frag_ends)
    print('query length distribution:', Counter(q_lens).most_common())

    # among the ref reads, how many end at the same coordinate as the alt reads?
    alt_end = alt_frag_ends[0][1]
    n_same_end = ends[alt_end]
    print(f'reads ending at same coordinate as alt reads: {n_same_end} / {len(ends.most_common()) and sum(ends.values())}')

    # fragment-level duplicate check: same (start, end, mq)
    dup_frags = [(k, v) for k, v in frags.items() if v > 1]
    print('fragment (start,end,mq) multiplicity>1:', dup_frags)
    print('total distinct fragments (by start,end):', len(set((r.reference_start, r.reference_start + r.query_alignment_length) for r in reads)))

    # check the normal: read ends distribution for comparison
    n = open_normal()
    nreads = [r for r in n.fetch('chr16', TGT, TGT + 1) if not r.is_secondary and not r.is_supplementary]
    nends = Counter((r.reference_start + r.query_alignment_length) for r in nreads)
    print('normal read end positions top:', nends.most_common(12))

    # Mate info: do the mates of the alt reads overlap the target? What do they show?
    print()
    print('== mates of alt reads ==')
    for r in reads:
        b = base_at(r)
        if b == 'G':
            mate = n if False else None
            try:
                mr = f.mate(r)
            except Exception as e:
                print('mate fetch failed', e)
                continue
            q = base_at(mr)
            if q is None:
                print(f"mate {mr.query_name[:30]} flag={mr.flag} does not overlap target; start={mr.reference_start+1} end={mr.reference_start+mr.query_alignment_length+1}")
            else:
                print(f"mate {mr.query_name[:30]} flag={mr.flag} base={mr.query_sequence[q]} bq={mr.query_qualities[q]} mq={mr.mapping_quality} start={mr.reference_start+1} qlen={mr.query_length}")
    f.close()
    n.close()


if __name__ == '__main__':
    main()