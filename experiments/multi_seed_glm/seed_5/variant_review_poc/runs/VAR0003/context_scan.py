#!/usr/bin/env python
"""VAR0003 custom context views (read-level only, derived from shared extractor logic).

  1. Window scan +/-60bp: per-position nonmajority-base counts by strand (error clusters).
  2. Per-nonref-read local mismatch profile in +/-40bp (noisy/damaged reads).
  3. Fragments carrying the alt at the target (pairing, start positions).
"""
import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

CHROM, POS1 = 'chr7', 71152318
POS0 = POS1 - 1
FLANK = 60


def window_scan(bam, name):
    rows = []
    start = max(0, POS0 - FLANK)
    end = POS0 + FLANK + 1
    for col in bam.pileup(CHROM, start, end, stepper='nofilter', max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=True):
        p = col.reference_pos
        if p < start or p >= end:
            continue
        f = {b: 0 for b in 'ACGT'}
        r = {b: 0 for b in 'ACGT'}
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            if b in f:
                tot += 1
                (r if aln.is_reverse else f)[b] += 1
        if tot < 10:
            continue
        bases = {b: f[b] + r[b] for b in 'ACGT'}
        maj = max(bases, key=bases.get)
        nonmaj = {b: n for b, n in bases.items() if n and b != maj}
        if not nonmaj:
            continue
        nb = max(nonmaj, key=nonmaj.get)
        print(f'  pos {CHROM}:{p+1} (off {p-POS0:+d}) tot={tot} alt={nb} {nonmaj[nb]}/{tot} '
              f'F/R={f[nb]}/{r[nb]} (maj {maj}={bases[maj]})')


def consensus(bam, p0, p1):
    """Majority base per reference position from the pileup (no fasta needed)."""
    cons = {}
    for col in bam.pileup(CHROM, p0, p1, stepper='nofilter', max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=True):
        p = col.reference_pos
        cnt = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[q].upper()] = cnt.get(aln.query_sequence[q].upper(), 0) + 1
        if cnt:
            cons[p] = max(cnt, key=cnt.get)
    return cons


def read_profiles(bam, name):
    print(f'  -- {name}: reads carrying a non-C base at target --')
    hits = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper='nofilter',
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            if b == 'C' or b not in 'ACGT':
                continue
            hits.setdefault(aln.query_name, (aln, q, b))
    if not hits:
        print('    (none)')
    for qn, (aln, q, b) in hits.items():
        pairs = [(qp, rp) for qp, rp in aln.get_aligned_pairs()
                 if qp is not None and rp is not None]
        if not pairs:
            continue
        p0, p1 = pairs[0][1], pairs[-1][1] + 1
        refseq = consensus(bam, min(p0, POS0 - 40), max(p1, POS0 + 41))
        seq = aln.query_sequence
        quals = aln.query_qualities
        bad = []
        for qp, rp in pairs:
            if not (POS0 - 40 <= rp <= POS0 + 40) or qp >= len(seq):
                continue
            rb = refseq.get(rp, 'N')
            qb = seq[qp].upper()
            bqv = quals[qp] if quals is not None else -1
            if qb != rb or (rp == POS0 and 0 <= bqv < 15):
                bad.append((rp + 1, qb + '>' + rb + f'(q{bqv})'))
        print(f'    {qn} strand={"R" if aln.is_reverse else "F"} MQ={aln.mapping_quality} '
              f'read1={aln.is_read1} start={aln.reference_start+1} end={aln.reference_end} '
              f'target={b}(q{quals[q] if quals is not None else "?"}) end_dist={min(q, len(seq)-1-q)}')
        print(f'      mismatches/lowQ +/-40bp: {bad}')


def fragment_view(bam, name):
    print(f'  -- {name}: fragments carrying a non-C base at target --')
    seen = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper='nofilter',
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            if b == 'C':
                continue
            seen[aln.query_name] = (aln, q, b)
    for qn, (aln, q, b) in seen.items():
        print(f'    {qn} base={b} R={aln.is_reverse} read1={aln.is_read1} read2={aln.is_read2} '
              f'q={aln.query_qualities[q] if aln.query_qualities is not None else "?"} '
              f'MQ={aln.mapping_quality} start={aln.reference_start+1} '
              f'mate={aln.next_reference_name}:{aln.next_reference_start+1}')


t = bam_access.open_tumor()
n = bam_access.open_normal()
for name, bam in (('TUMOR', t), ('NORMAL', n)):
    print(f'==== {name} window scan +/-{FLANK}bp ====')
    window_scan(bam, name)
    print(f'==== {name} read profiles ====')
    read_profiles(bam, name)
    print(f'==== {name} fragments ====')
    fragment_view(bam, name)