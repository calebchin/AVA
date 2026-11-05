import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 73231719
bam = open_tumor()
alts = []
for r in bam.fetch(CHROM, POS, POS+1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
        continue
    for qpos, rpos in r.get_aligned_pairs():
        if rpos == POS and r.query_sequence[qpos] == 'G':
            alts.append(r)
            break
for r in alts:
    mism = []
    for qpos, rpos in r.get_aligned_pairs():
        if rpos is None or qpos is None:
            continue
        if r.query_sequence[qpos].upper() != selfref(rpos):
            pass
    print("alt read cigar", r.cigarstring)
    print("  ", r.query_name, "start", r.reference_start, "strand", '-' if r.is_reverse else '+', "mq", r.mapping_quality)
bam.close()

# Need reference sequence: use alignment's get_forward_sequence comparisons vs ref via pysam.get_reference_sequence if fasta available
