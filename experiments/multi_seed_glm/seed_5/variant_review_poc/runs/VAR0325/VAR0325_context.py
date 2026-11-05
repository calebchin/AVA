import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr18", 136334

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    it = f.fetch(chrom, pos-1, pos)
    lens, n = [], 0
    for r in it:
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        lens.append(r.query_length); n += 1
    print(name, "reads at site:", n, "read lengths:", sorted(set(lens)))
    # pileup of flanking window: count alt-like mismatches at neighbors
    f.close()
