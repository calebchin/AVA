import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr13", 67605863
ZPOS = POS - 1

t = open_tumor()
lens = collections.Counter()
for r in t.fetch(CHROM, ZPOS, ZPOS + 1):
    if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped):
        lens[r.cigarstring.split('M')[0] if r.cigarstring.endswith('M') else 'other'] += 1
print("tumor read length profile:", dict(lens))

# full detail of alt reads
for r in t.fetch(CHROM, ZPOS, ZPOS + 1):
    qpos = dict((qp, rp) for qp, rp in r.get_aligned_pairs()).get(ZPOS)
    if qpos is None: continue
    if r.query_sequence and len(r.query_sequence) > qpos and r.query_sequence[qpos] == "T":
        print("---ALT READ---")
        print("name:", r.query_name, "flag:", r.flag, "mapq:", r.mapping_quality, "cigar:", r.cigarstring)
        print("MD:", r.get_tag("MD") if r.has_tag("MD") else "none")
        print("BQ around variant:", list(r.query_qualities[max(0,qpos-5):qpos+6]))
        print("start:", r.reference_start, "mate:", r.next_reference_start, "tlen:", r.template_length)
