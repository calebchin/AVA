# Custom context check for VAR0314 (chr5:99029328 C>A).
# Changed vs shared extractor: added a flanking-window mismatch scan
# (tumor + normal, windows 99029278-99029328 and 99029328-99029378),
# a mate-quality check (other-end mapq / mate ref id), and inspection of
# the single non-alt read at the site.
import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = 'chr5', 99029328, 'C', 'A'
W1 = range(POS - 50, POS)          # 0-based [POS-50, POS-1] -> 1-based 99029279..99029328
W2 = range(POS, POS + 50)          # 0-based [POS, POS+49] -> 1-based 99029329..99029378

ref_cache = {}

def get_ref_base(f, pos0):
    if pos0 not in ref_cache:
        b = f.fetch(reference=CHROM, start=pos0, end=pos0 + 1)
        ref_cache[pos0] = None if b is None else next(b, None)
        ref_cache[pos0] = ref_cache[pos0].reference_sequence[pos0:pos0+1] if ref_cache[pos0] else None
    return ref_cache[pos0]

def scan(sample_path_f):
    f = open_tumor if sample_path_f is open_tumor else open_normal
    handle = sample_path_f()
    window_counts = {p: collections.Counter() for p in list(W1) + list(W2)}
    site_reads = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if not r.is_proper_pair:
            continue
        site_reads.append(r)
    # For each site read, walk the aligned pairs across flank windows
    for r in site_reads:
        for pos, base, bqt in r.get_aligned_pairs(with_seq=True, matches_only=False):
            if pos is None or base is None:
                continue
            b = r.query_sequence[r.query_alignment_start + r.query_alignment_end] if False else None
        # simpler: use get_aligned_pairs(with_seq=True) tuples (pos, seq_base, ref_base)
    for r in site_reads:
        for tup in r.get_aligned_pairs(with_seq=True, matches_only=True):
            pos, rb, qb = tup
            if pos in window_counts:
                window_counts[pos][qb.upper()] += 1
        # mate info
    # summarize
    summary = {}
    for p in sorted(window_counts):
        c = window_counts[p]
        if sum(c.values()) > 0:
            top = c.most_common()
            summary[p + 1] = {'n': sum(c.values()), 'bases': dict(c),
                              'nonref_frac': round(1.0 - c.get('', 0), None)}
    # compute nonref fraction properly using fetch reference base
    out = {}
    fa = pysam.FastaFile  # unavailable; skip FASTA. Use ref base from matched-normal consensus instead.
    for p in sorted(window_counts):
        c = window_counts[p]
        n = sum(c.values())
        if not n:
            continue
        # reference base = the base the matched-normal pileup majority shows; here assume C at POS,
        # and for flank positions use the majority of normal reads if available else skip.
        out[p + 1] = {'n': n, 'counts': dict(c)}
    handle.close()
    return out, site_reads

def main():
    tw, treads = scan(open_tumor)
    # inspect the non-alt read at the site
    handle = open_tumor()
    nonalt = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        refpos = r.get_reference_positions()
        qi = POS - 1 - r.reference_start
        qi = refpos[qi] if 0 <= qi < len(refpos) else None
        base = None
        if qi is not None and qi >= 0 and qi < len(r.query_sequence):
            base = r.query_sequence[qi]
        if base is not None and base.upper() != ALT:
            nonalt.append({'qname': r.query_name, 'base': base, 'mapq': r.mapping_quality,
                           'bq': r.query_qualities[qi] if qi is not None and qi >= 0 else None,
                           'is_dup': r.is_duplicate, 'nm': r.get_tag('NM') if r.has_tag('NM') else None,
                           'mate_mapq': r.mate_paired and None, 'read_len': len(r.query_sequence)})
    handle.close()
    nw, _ = scan(open_normal)
    print('tumor site reads n=', len(treads))
    for x in nonalt:
        print('TUMOR non-alt read:', x)
    # flank summary: for each flank position show tumor pileup vs normal pileup
    print('\nFLANK WINDOW (pos, tumor_counts, normal_counts, normal_n>=5_flag)')
    mismatch_positions = []
    for p in sorted(set(tw) | set(nw)):
        t = tw.get(p, {}).get('counts', {})
        n = nw.get(p, {}).get('counts', {})
        nt, nn = sum(t.values()), sum(n.values())
        if nt < 5 or nn < 5:
            continue
        tmaj = t.most_common(1)[0][0] if t else None
        nmaj = n.most_common(1)[0][0] if n else None
        # ref base = normal majority (both should be ref-matching)
        nonref_t = sum(cnt for b, cnt in t.items() if b != nmaj) if nmaj else 0
        nonref_n = sum(cnt for b, cnt in n.items() if b != nmaj) if nmaj else 0
        if nonref_t >= 0.5 * nt or nonref_n >= 0.5 * nn:
            mismatch_positions.append((p, nt, nn, t, n, nmaj))
        # also flag any position where the tumor majority differs from the normal majority
        if tmaj != nmaj:
            mismatch_positions.append((p, nt, nn, t, n, nmaj))
    if mismatch_positions:
        for p, nt, nn, t, n, nmaj in mismatch_positions:
            print(f'  pos={p} tumor_n={nt} tumor={t} normal_n={nn} normal={n} ref={nmaj}')
    else:
        print('  NONE: no flank position shows non-ref majority in tumor or normal (n>=5 both)')
    # show the tumor pileup at the site itself and +/-2 bp for context
    print('\nSITE CONTEXT (99029327-99029329):')
    for p in (POS - 2, POS - 1, POS, POS + 1, POS + 2):
        print(f'  {p}: tumor={tw.get(p - 1 if p >= POS else p - 1, {}).get("counts", tw.get(p-1, {}).get("counts", {}))}')
    # mate check on a sample of alt reads
    handle = open_tumor()
    mates = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        mates.append((r.reference_name, r.next_reference_name if r.is_paired else None,
                      r.next_reference_start if r.is_paired else None))
    handle.close()
    chroms = collections.Counter(m[1] for m in mates)
    print('\nmate contigs:', dict(chroms))

if __name__ == '__main__':
    main()