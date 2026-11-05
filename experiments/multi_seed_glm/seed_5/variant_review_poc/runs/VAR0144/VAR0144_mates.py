import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS, ALT = "chr8", 112776482, "C"
pos0 = POS - 1
tf = open_tumor()

# collect alt reads
names = set()
pile = tf.pileup(CHROM, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0)
for p in pile:
    if p.reference_pos != pos0: continue
    for r in p.pileups:
        a = r.alignment
        if a.is_unmapped or r.is_del or r.is_refskip or r.query_position is None: continue
        if a.query_sequence[r.query_position] == ALT:
            names.add(a.query_name)

# now scan all reads overlapping locus; group by fragment (name) and see mate base
frag = collections.defaultdict(list)
for p in tf.pileup(CHROM, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
    if p.reference_pos != pos0: continue
    for r in p.pileups:
        a = r.alignment
        if a.is_unmapped or r.is_del or r.is_refskip or r.query_position is None: continue
        frag[a.query_name].append(a.query_sequence[r.query_position])

alt_frags = [n for n in names]
print("alt-supporting fragments:", len(alt_frags))
for n in sorted(alt_frags):
    print(" ", n, "fragment bases at locus:", frag.get(n))

tf.close()