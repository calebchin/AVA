# Custom probe for VAR0319 chr7:150016450 A>C
# Adds: reference context, per-read mismatch positions for alt reads,
# strand-specific error profile in a +/-50bp window, aggregate error counts.
import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import collections
from statistics import median

CHROM, POS, REF, ALT = 'chr7', 150016450, 'A', 'C'
POS0 = POS - 1  # 0-based

def fetch_window(aln, chrom, start0, end0):
    return [r for r in aln.fetch(chrom, start0, end0) if not r.is_duplicate and not r.is_secondary and not r.is_supplementary]

def read_base_at(read, pos0):
    """Return aligned base at reference pos0, or None."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            base = read.query_sequence[qpos]
            qual = read.query_qualities[qpos] if read.query_qualities else None
            return base, qual
    return None, None

def mismatches_of(read, refseq, wstart0):
    """List of (ref_pos, ref_base, read_base, bq) for aligned mismatches."""
    out = []
    if read.query_sequence is None:
        return out
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if wstart0 <= rpos < wstart0 + len(refseq):
            rbase = refseq[rpos - wstart0]
            qbase = read.query_sequence[qpos]
            if qbase != rbase:
                bq = read.query_qualities[qpos] if read.query_qualities else None
                out.append((rpos, rbase, qbase, bq))
    return out

def refseq_for(aln, chrom, start0, length):
    """Infer reference window by stacking reads (no fasta available)."""
    counts = [collections.Counter() for _ in range(length)]
    for r in aln.fetch(chrom, start0, start0 + length):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.query_sequence is None:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if start0 <= rpos < start0 + length:
                counts[rpos - start0][r.query_sequence[qpos]] += 1
    return ''.join(c.most_common(1)[0][0] if c else 'N' for c in counts)

for name, opener in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
    aln = opener()
    W = 60
    wstart0 = POS0 - W
    wlen = 2 * W + 1
    refseq = refseq_for(aln, CHROM, wstart0, wlen)
    print('\n=== %s ===' % name)
    print('inferred ref window [%d-%d]:' % (wstart0 + 1, wstart0 + wlen), refseq)
    print('context around site: ...%s[%s->]%s...' % (refseq[W - 10:W], REF, refseq[W + 1:W + 11]))
    reads = fetch_window(aln, CHROM, POS0 - 2, POS0 + 3)
    n = 0
    per_read = []
    alt_reads = []
    fwd_err = collections.Counter(); rev_err = collections.Counter()
    fwd_cov = 0; rev_cov = 0
    for r in reads:
        if r.is_unmapped or r.query_sequence is None:
            continue
        base, bq = read_base_at(r, POS0)
        if base is None:
            continue
        n += 1
        if r.is_reverse: rev_cov += 1
        else: fwd_cov += 1
        mis = mismatches_of(r, refseq, wstart0)
        nmis = len(mis)
        # errors excluding the candidate site itself
        other = [(p, rb, qb, b) for (p, rb, qb, b) in mis if p != POS0]
        if r.is_reverse:
            rev_err[nmis] += 1
        else:
            fwd_err[nmis] += 1
        is_alt = (base == ALT)
        if is_alt:
            alt_reads.append({'read': r.query_name, 'strand': '-' if r.is_reverse else '+',
                              'mapq': r.mapping_quality, 'bq': bq, 'n_mis_window': nmis,
                              'other_mis': [(p + 1, rb, qb, b) for (p, rb, qb, b) in other],
                              'start': r.reference_start + 1, 'mate_on_rev': r.mate_is_reverse,
                              'pos_in_read': None})
        per_read.append(base)
    print('reads overlapping site (primary, non-dup):', n, 'fwd/rev cov:', fwd_cov, '/', rev_cov)
    print('base counts at site:', collections.Counter(per_read))
    print('NM-in-window distribution fwd:', dict(fwd_err), 'rev:', dict(rev_err))
    # position-in-read detail for alt reads
    fresh = list(aln.fetch(CHROM, POS0 - 1, POS0))
    for r in fresh:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.query_sequence is None:
            continue
        qpos_rpos = [(q, p) for (q, p) in r.get_aligned_pairs(matches_only=True) if p == POS0]
        if not qpos_rpos:
            continue
        qpos, _ = qpos_rpos[0]
        base = r.query_sequence[qpos]
        if base != ALT:
            continue
        bq = r.query_qualities[qpos] if r.query_qualities else None
        # distance to ends in aligned read coords
        aligned = [(q, p) for (q, p) in r.get_aligned_pairs(matches_only=True)]
        dstart = aligned[0][0]  # query idx of first aligned base
        dend = len(r.query_sequence) - aligned[-1][0] - 1
        mis = mismatches_of(r, refseq, wstart0)
        print('ALTREAD %s strand=%s mapq=%d bq=%s posInRead=%d distToQStart=%d distToQEnd=%d readLen=%d nmTag=%s mismInWin=%s' % (
            r.query_name, '-' if r.is_reverse else '+', r.mapping_quality, bq, qpos,
            qpos - dstart if False else (qpos - aligned[0][0]), dend, len(r.query_sequence),
            r.get_tag('NM') if r.has_tag('NM') else '?',
            [('%d%s>%s' % (p + 1 - wstart0, rb, qb)) for (p, rb, qb, b) in mis]))
        # read sequence context in a small window: gather bases +-6 around variant
        ctx = {}
        for q, p in r.get_aligned_pairs(matches_only=True):
            if POS0 - 8 <= p <= POS0 + 8:
                ctx[p - POS0] = r.query_sequence[q]
        print('   read context vs ref:', {k: (v, ('=' if (k >= 0 and refseq[W + k] == v) else ('REF=' + refseq[W + k] if -60 <= k + W < wlen else '?'))) for k, v in sorted(ctx.items())})
    aln.close()
print('\nprobe done')