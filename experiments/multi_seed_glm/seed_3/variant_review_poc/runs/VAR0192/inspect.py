import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam
POS = 115833228  # 0-based for chrom position 115833229
tf = open_tumor()
for read in tf.fetch('chr2', POS, POS+1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    seq = read.query_sequence
    qual = read.query_qualities
    if seq is None or len(seq) <= POS - read.reference_start:
        continue
    off = POS - read.reference_start
    if seq[off] == 'A':
        print(f"tumor alt read: {read.query_name} flag={read.flag} start={read.reference_start} end={read.reference_end} len={len(seq)} mate_start={read.next_reference_start} cigar={read.cigarstring[:40]} bq={qual[off] if qual is not None else 'NA'} NM={read.get_tag('NM') if read.has_tag('NM') else 'NA'}")
nf = open_normal()
cnt = 0
for read in nf.fetch('chr2', POS, POS+1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    seq = read.query_sequence
    if seq and (POS - read.reference_start) < len(seq) and seq[POS - read.reference_start] == 'A':
        cnt += 1
print(f"normal alt reads: {cnt}")
