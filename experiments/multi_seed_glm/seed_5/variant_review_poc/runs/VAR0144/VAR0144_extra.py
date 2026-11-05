import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 112776482, "G", "C"
pos0 = POS - 1

tf = open_tumor()
nf = open_normal()

def pileup_counts(f, chrom, pos0):
    c = collections.Counter()
    for p in f.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
        if p.reference_pos != pos0:
            continue
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment.query_sequence[r.query_position] if r.query_position is not None else None
            c[q] += 1
    return c

print("tumor pileup:", dict(pileup_counts(tf, CHROM, pos0)))
print("normal pileup:", dict(pileup_counts(nf, CHROM, pos0)))

# Alt reads detail: mate info, cigar, nm tags, other mismatches along the read near locus
print("\n--- tumor alt reads detail ---")
for p in tf.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
    if p.reference_pos != pos0:
        continue
    for r in p.pileups:
        a = r.alignment
        if a.is_unmapped or r.is_del or r.is_refskip or r.query_position is None:
            continue
        if a.query_sequence[r.query_position] != ALT:
            continue
        nm = a.get_tag("NM") if a.has_tag("NM") else None
        print(f"  {a.query_name} strand={'+-'[a.is_reverse]} mapq={a.mapping_quality} cig={a.cigarstring[:40]} "
              f"pos={a.reference_start} mate={a.next_reference_name}:{a.next_reference_start if a.next_reference_start is not None else '?'} "
              f"proper={a.is_proper_pair} nm={nm}")

# Mismatch context in a window around the locus among ALL tumor reads (simple consensus of mismatches)
print("\n--- tumor mismatch profile window 150bp ---")
import pysam
w0, w1 = pos0 - 75, pos0 + 75
mism = collections.Counter()
for p in tf.pileup(CHROM, w0, w1, truncate=False, stepper="nofilter", min_base_quality=0):
    for r in p.pileups:
        if r.is_del or r.is_refskip or r.query_position is None:
            continue
        b = r.alignment.query_sequence[r.query_position]
        refb = tf.get_reference_sequence().upper()[p.reference_pos] if tf.get_reference_sequence() else "?"
        # safer: use r.alignment.get_reference_sequence? fallback skip
        try:
            refb = r.alignment.reference_id and tf.get_reference_sequence(p.reference_pos, p.reference_pos+1).upper()
        except Exception:
            refb = None
        if refb and b.upper() != refb and p.reference_pos != pos0:
            mism[p.reference_pos + 1] += 1
print("top mismatch positions (non-target):", mism.most_common(10))
tf.close(); nf.close()