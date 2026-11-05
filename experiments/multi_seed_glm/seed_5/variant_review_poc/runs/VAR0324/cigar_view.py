import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom, pos0 = "chr9", 85626697
def check(bam, label):
    seen = collections.Counter()
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
            alt = pu.alignment.query_sequence[pu.query_position]=="C"
            c = a.cigarstring
            # summarize: replace run of M with len
            s = re.sub(r'M(\d+)?', 'M', c)
            seen[(alt, s)] += 1
    print(label)
    for (alt, s), n in seen.most_common(10):
        print("  %s n=%d cigar=%s" % ("ALT" if alt else "REF", n, s))
check(open_tumor(), "TUMOR")
check(open_normal(), "NORMAL")
