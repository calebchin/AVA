import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor
import pysam
CH, POS, REF, ALT = 'chr17', 4863607, 'C', 'T'
t = open_tumor()
for read in t.fetch(CH, POS-1, POS):
    if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_unmapped:
        continue
    refpos = read.get_reference_positions()
    if POS-1 not in refpos:
        continue
    qpos = refpos[POS-1]
    seq = read.query_sequence
    qual = read.query_qualities
    base = seq[qpos]
    print('read', read.query_name, 'flag', read.flag, 'len', len(seq), 'start', read.reference_start,
          'end', read.reference_end, 'cigar', read.cigarstring)
    print('base at site:', base, 'BQ', qual[qpos], 'qpos', qpos, 'dist_to_left_end', qpos, 'dist_to_right_end', len(seq)-1-qpos)
    print('nm', read.get_tag('NM') if read.has_tag('NM') else None)
    print('context seq', seq[max(0,qpos-5):qpos+6], 'qual', list(qual[max(0,qpos-5):qpos+6]))
    # count mismatches vs ref via aligned pairs
    ref_bases = []
    for r in t.pileup(CH, POS-1, POS, truncate=True):
        if r.reference_pos == POS-1:
            ref_bases = [p.alignment.query_sequence[p.query_position] for p in r.pileupreads if p.query_position is not None and not p.alignment.is_secondary and not p.alignment.is_supplementary]
    print('nonzero-MD mismatches count:', sum(1 for _ in []) )
