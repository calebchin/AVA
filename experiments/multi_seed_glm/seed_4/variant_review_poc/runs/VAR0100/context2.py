import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from collections import Counter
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
    alt_rec = []
    ends = Counter()
    for r in reads:
        b = base_at(r)
        ends[r.reference_start + r.query_alignment_length] += 1
        if b is not None and r.query_sequence[b] == 'G':
            alt_rec.append(r)
    print('tumor reads ending at coordinate 4764299 (as alt reads):', ends[4764299], 'total reads', sum(ends.values()))
    print('tumor top end positions:', ends.most_common(8))

    n = open_normal()
    nreads = [r for r in n.fetch('chr16', TGT, TGT + 1) if not r.is_secondary and not r.is_supplementary]
    nends = Counter((r.reference_start + r.query_alignment_length) for r in nreads)
    print('normal reads ending at 4764299:', nends[4764299], 'total', sum(nends.values()))
    print('normal top end positions:', nends.most_common(8))

    # strand + end distribution cross-tab in tumor
    tab = Counter()
    for r in reads:
        tab[(r.is_reverse, r.reference_start + r.query_alignment_length == 4764299)] += 1
    print('tumor (is_reverse, ends_at_4764299):', dict(tab))

    print()
    print('== mates of the 4 alt reads ==')
    for r in alt_rec:
        try:
            mr = f.mate(r)
        except Exception as e:
            print(f"altread {r.query_name[:30]} start={r.reference_start+1} mq={r.mapping_quality}: mate fetch failed {e}")
            continue
        q = base_at(mr)
        info = f"flag={mr.flag} mq={mr.mapping_quality} start={mr.reference_start+1} qlen={mr.query_length}"
        if q is None:
            print(f"altread {r.query_name[:20]} -> mate {info} does NOT overlap target (overlap region [start,end]={[mr.reference_start, mr.reference_start+mr.query_alignment_length]})")
        else:
            print(f"altread {r.query_name[:20]} -> mate {info} base={mr.query_sequence[q]} bq={mr.query_qualities[q]}")
    f.close()
    n.close()


if __name__ == '__main__':
    main()