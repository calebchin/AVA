import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
chrom, pos0 = "chr9", 85626697
bam = open_tumor()
n = 0
for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
    if pr.reference_pos != pos0: continue
    for pu in pr.pileups:
        a = pu.alignment
        if pu.alignment.query_sequence[pu.query_position] != "C": continue
        n += 1
        if n > 3: break
        raw = bam.get_aligned_reads.__class__ if False else None
        seg = next(iter(bam.fetch(chrom, a.reference_start, a.reference_end or a.reference_start+1)))
        print("name", a.query_name[:12], "start", a.reference_start)
        print("  cigarstring:", repr(a.cigarstring), "cigartuples:", repr(a.cigartuples))
        print("  NM", a.get_tag("NM"), "query_len", a.query_length, "ref_end", a.reference_end)
    if n > 3: break
