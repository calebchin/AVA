import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import pysam
import json
from bam_access import open_tumor, open_normal

chrom = 'chr1'; pos = 151033065  # 1-based
pos0 = pos - 1

tf = open_tumor()
# fetch reads overlapping the site
reads = [r for r in tf.fetch(chrom, pos0, pos0+1)]
print("n reads at site:", len(reads))
alt_reads = []
for r in reads:
    if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    a = r.get_aligned_pairs(with_seq=True)
    # find base at pos0
    for q, ref, refb in a:
        if q is not None and ref == pos0:
            base = r.query_sequence[q]
            bq = r.query_qualities[q]
            if base == 'C':
                alt_reads.append((r, q, bq))
            break

for r, q, bq in alt_reads:
    print("ALT read:", r.query_name)
    print("  flag:", r.flag, "mapq:", r.mapping_quality, "cigar:", r.cigarstring if len(r.cigarstring)<200 else r.cigarstring[:200])
    print("  start:", r.reference_start, "end:", r.reference_end, "len:", r.infer_read_length())
    print("  NM tag:", r.get_tag('NM') if r.has_tag('NM') else None)
    print("  pos of alt in read:", q, " read len ~", r.query_length if hasattr(r,'query_length') else '?')
    # enumerate all mismatches along read
    mm = []
    for p, ref, refb in r.get_aligned_pairs(with_seq=True):
        if p is not None and ref is not None and refb is not None:
            rb = refb.upper()
            if r.query_sequence[p] != rb:
                mm.append((ref+1, r.query_sequence[p], rb, r.query_qualities[p]))
    print("  mismatches (refpos,read,refBQ):", mm)
    print("  seq[", max(0,q-10), ":", q+10, "] =", r.query_sequence[max(0,q-10):q+10])
    print("  qual around:", r.query_qualities[max(0,q-10):q+10])

# context: pileup around locus for mismatches in nearby positions (window +-3) of all reads
print("\n-- ref base at locus:", tf.fetch(chrom, pos0, pos0+1).reference_sequence if hasattr(tf,'reference_sequence') else 'n/a (no reference loaded)')
tf.close()
