import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import bam_access

REF = 'ACGT'


def base_at(aln, refpos):
    """Return (base, bq) at 1-based refpos for this alignment, else None."""
    pos0 = refpos - 1
    if pos0 < aln.reference_start:
        return None
    consumed = 0
    qpos = None
    if aln.cigartuples is None:
        return None
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            if consumed <= pos0 < consumed + l:
                qpos = consumed + (pos0 - consumed)
                break
            consumed += l
        elif op == 4:
            continue
        elif op in (1, 2, 3):
            if op == 1:
                if consumed <= pos0 < consumed + l:
                    return ('I', None)
                consumed += l
            elif op == 2 or op == 3:
                if consumed <= pos0 < consumed + l:
                    return ('D', None)
                consumed += l if op == 2 else -l if op == 3 else 0
    else:
        return None
    if qpos is None or qpos >= len(aln.query_sequence):
        return None
    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
    return (aln.query_sequence[qpos].upper(), bq)


def alt_reads(bam, chrom, pos1, alt):
    pos0 = pos1 - 1
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper='nofilter',
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln, q = pr.alignment, pr.alignment.query_sequence
            if q is None or pr.query_position is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if q[pr.query_position].upper() == alt:
                out.append(aln)
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    window = list(range(26774286, 26774293))

    def show(tag, bam, alt):
        reads = alt_reads(bam, 'chr4', 26774289, alt)
        print(f'=== {tag}: {len(reads)} alt reads; bases across 26774286-26774292 (ref: C G C T T G C?)')
        for a in reads:
            cells = []
            for p in window:
                r = base_at(a, p)
                if r is None:
                    cells.append('--')
                else:
                    b, bq = r
                    cells.append(f'{b}/{bq}' if bq is not None else b)
            print(' ', a.query_name, 'fwd' if not a.is_reverse else 'rev', '|', ' '.join(cells))
        # background per-tumor-read: do any REF reads carry T at 287/288?
        count_T = {p: 0 for p in window}
        for col in bam.pileup('chr4', min(window) - 1, max(window), stepper='nofilter',
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if base_at(aln, 26774289) is None or base_at(aln, 26774289)[0] != 'T':
                    continue
                pos0 = col.reference_pos
                # counts handled elsewhere
        return

    show('TUMOR', bt, 'T')
    show('NORMAL', bn, 'T')

    # count T alleles at each window position in both samples (primary reads)
    for tag, bam in (('TUMOR', bt), ('NORMAL', bn)):
        print(f'--- {tag} T-per-position (primary reads):')
        for p in window:
            pos0 = p - 1
            n = 0
            for col in bam.pileup('chr4', pos0, pos0 + 1, truncate=True, stepper='nofilter',
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != pos0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                        continue
                    if pr.query_position is None or aln.query_sequence is None:
                        continue
                    if aln.query_sequence[pr.query_position].upper() == 'T':
                        n += 1
            print('   ', p, 'T count =', n)
    bt.close(); bn.close()


if __name__ == '__main__':
    main()