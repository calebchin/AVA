import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import pysam
from bam_access import open_tumor, open_normal

POS = 4764292
TGT = POS - 1
CIGAR = pysam.__name__  # unused


def pairs_of(r):
    return r.get_aligned_pairs(matches_only=False)


def base_at(r):
    for q, p in r.get_aligned_pairs(matches_only=False):
        if p == TGT and q is not None:
            return q
    return None


def main():
    f = open_tumor()
    reads = [r for r in f.fetch('chr16', TGT, TGT + 1) if not r.is_secondary and not r.is_supplementary]
    print('== DETAIL of the 4 ALT (G) reads and a ref subset ==')
    detail_alt = []
    detail_ref = []
    for r in reads:
        q = base_at(r)
        if q is None:
            print('NOBASE', r.query_name, r.flag)
            continue
        rec = dict(name=r.query_name, flag=r.flag, qlen=r.query_length,
                   alen=r.query_alignment_length, start=r.reference_start,
                   mate=r.next_reference_start, mq=r.mapping_quality,
                   q_idx=q, base=r.query_sequence[q], bq=r.query_qualities[q],
                   nm=r.get_tag('NM') if r.has_tag('NM') else None,
                   clipL=r.cigar[0] if r.cigar and r.cigar[0][0] != 0 else None,
                   seq=r.query_sequence, quals=r.query_qualities)
        if rec['base'] == 'G':
            detail_alt.append(rec)
        else:
            detail_ref.append(rec)

    for rec in detail_alt:
        q = rec['q_idx']
        s = rec['seq']
        qs = rec['quals']
        print()
        print(f"--- {rec['name']} flag={rec['flag']} qlen={rec['qlen']} alen={rec['alen']} start={rec['start']+1} mq={rec['mq']} q_idx={q} base={rec['base']} bq={rec['bq']} nm={rec['nm']}")
        print(f"   context 5'..3' around target: {s[max(0,q-10):q]} [{s[q]}] {s[q+1:q+11]}")
        print(f"   bqs around: {list(qs[max(0,q-10):q+11])}")
        print(f"   dist to 5'end={q+1}, to 3'end={rec['qlen']-q}")

    # distribution of read lengths at this site
    print()
    print('== read length distribution at site (tumor) ==')
    from collections import Counter
    print(Counter((r.query_length, r.is_reverse, r.query_name[-2:]) for r in detail_ref + detail_alt).most_common(20))
    print('mate starts for alt reads:', [r['mate'] + 1 for r in detail_alt])
    print('names:', [r['name'] for r in detail_alt])

    # low-BQ ref bases at same target base? ref base qualities
    import statistics
    refbqs = [r['bq'] for r in detail_ref]
    print('ref bq mean/med/min:', round(statistics.mean(refbqs), 1), statistics.median(refbqs), min(refbqs))
    # position of target within ref reads (cycle position distribution)
    cycles = [r['q_idx'] + 1 for r in detail_ref]
    print('ref q_idx+1: min/med/max:', min(cycles), statistics.median(cycles), max(cycles))
    print('ref reads with target within last 15bp of read:', sum(1 for c, r in zip(cycles, detail_ref) if r['qlen'] - c <= 15), '/', len(cycles))
    # tumor: alt cycle positions
    print('alt reads q_idx+1 (cycle):', [r['q_idx'] + 1 for r in detail_alt], 'qlen:', [r['qlen'] for r in detail_alt])

    # local context: any other nearby low-VAF G positions among the same 4 reads (suggesting a shared error)
    print()
    print('== neighboring variant context: pileup across chr16:4764242-4764342 ==')
    from collections import defaultdict
    counts = defaultdict(lambda: defaultdict(int))
    qual_sum = defaultdict(list)
    for r in f.fetch('chr16', 4764240, 4764342):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for q, p in r.get_aligned_pairs(matches_only=True):
            if p is None:
                continue
            counts[p][r.query_sequence[q]] += 1
            qual_sum[p][r.query_sequence[q]].append(r.query_qualities[q])
    for p in sorted(counts):
        d = counts[p]
        tot = sum(d.values())
        alt = {b: c for b, c in d.items() if (b != 'A' and p == TGT) or (p != TGT and c <= max(2, int(0.02 * tot)))}
        if p == TGT or (max(c for b, c in d.items() if b not in ('A',)) > 0 if False else False):
            pass
    # print window summary for low-frequency non-ref alleles
    refbases = defaultdict(str)
    # find per-base most-common allele
    for p in sorted(counts):
        d = counts[p]
        tot = sum(d.values())
        common, cn = max(d.items(), key=lambda kv: kv[1])
        others = [(b, c) for b, c in d.items() if b != common]
        flag = ' <<< TARGET' if p == TGT else ''
        if p == TGT or (tot - cn) > 0 and (tot - cn) >= 2:
            print(f"{p+1}: depth={tot} common={common}/{cn} noncommon={others} mean_bq_noncommon=" +
                  str({b: round(statistics.mean(qual_sum[p][b]),1) for b, c in others}) + flag)
    f.close()


if __name__ == '__main__':
    main()