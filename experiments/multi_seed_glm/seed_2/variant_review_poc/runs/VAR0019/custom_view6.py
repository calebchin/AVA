import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
# copy-B equivalent site: read1 primary start 23941226 -> XA 24000030 ; site 23941275 -> 24000079
bt = bam_access.open_tumor()
bn = bam_access.open_normal()
for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
    cnt = collections.Counter(); mqs = []
    for a in bam.fetch("chr22", 24000078, 24000080):
        for qs, rp in a.get_aligned_pairs(matches_only=True):
            if rp == 24000079:
                b = a.query_sequence[qs].upper()
                q = a.query_qualities[qs]
                cnt[(b, a.mapping_quality//20*20)] += 1
                mqs.append(a.mapping_quality)
    print(name, "copy-B pileup at chr22:24000079:", dict(cnt))
    if mqs: print("   mq median:", sorted(mqs)[len(mqs)//2], "n:", len(mqs))
