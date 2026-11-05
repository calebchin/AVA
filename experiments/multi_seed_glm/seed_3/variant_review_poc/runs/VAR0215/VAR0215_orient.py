import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr16", 35201211; POS0 = POS1 - 1
bn = bam_access.open_normal()
r = collections.defaultdict(collections.Counter)
for col in bn.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                     max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        a = pr.alignment; q = pr.query_position
        if q is None or a.query_sequence is None: continue
        r["f" if not a.is_reverse else "r"][a.query_sequence[q].upper()] += 1
print("NORMAL at site, RAW read-space bases by strand:", dict(r))
bn.close()
