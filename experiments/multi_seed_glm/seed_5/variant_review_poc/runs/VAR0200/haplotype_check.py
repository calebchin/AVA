import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

POS0 = 159049176
TARGET = POS0 - 25  # 0-based; 1-based 159049152
LO, HI = TARGET - 8, TARGET + 8
LOP, HIP = POS0 - 6, POS0 + 6

def seg(aln, lo, hi):
    """Query bases aligned to ref positions lo..hi (inclusive), '*' = deletion/skip."""
    out = []
    for rp, q in aln.get_aligned_pairs(matches_only=False):
        if rp is None:
            continue
        if lo <= rp <= hi:
            out.append(aln.query_sequence[q].upper() if q is not None else '*')
    return ''.join(out)

bam = bam_access.open_tumor()
a_reads, g_reads, p0_reads = [], [], []
for col in bam.pileup('chr1', TARGET, TARGET + 1, truncate=True, stepper='nofilter',
                      max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != TARGET:
        continue
    for pr in col.pileups:
        a = pr.alignment
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        b = a.query_sequence[q].upper()
        row = (('R' if a.is_reverse else 'F'), a.mapping_quality, a.query_name[-16:],
               seg(a, LO, HI), seg(a, LOP, HIP), a.cigarstring)
        (a_reads if b == 'A' else g_reads).append(row)

for col in bam.pileup('chr1', POS0, POS0 + 1, truncate=True, stepper='nofilter',
                      max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        p0_reads.append((a.query_sequence[q].upper(),
                         ('R' if a.is_reverse else 'F'), a.mapping_quality,
                         a.query_name[-16:], seg(a, LOP, HIP), a.cigarstring))
bam.close()

def rows(tag, rr):
    print(tag)
    for s, mq, nm, s1, s2, cig in sorted(rr, key=lambda r: (r[0], -r[1])):
        print('   %s MQ%3d %-16s M25ctx[%s]  P0ctx[%s]  %s' % (s, mq, nm, s1, s2, cig))

rows('A-allele reads @M25 (tumor):', a_reads)
rows('G-allele reads @M25 (tumor, all):', g_reads)
rows('Reads at P0 (tumor):', p0_reads)