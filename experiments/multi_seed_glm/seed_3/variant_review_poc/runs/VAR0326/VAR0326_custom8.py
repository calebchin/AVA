import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr7", 115563236
p0 = pos - 1

def count_T_at(fh, rp_target):
    cnt, tot = 0, 0
    for read in fh.fetch(chrom, rp_target, rp_target+1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
        seq = read.query_sequence
        if seq is None: continue
        tot += 1
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == rp_target:
                if seq[qp] == "T": cnt += 1
                break
    return cnt, tot

tnm = open_normal()
for rp, label in ((p0+1, "p0+1"), (p0, "p0")):
    c1, t1 = count_T_at(open_tumor(), rp)
    c2, t2 = count_T_at(tnm, rp)
    print(f"{label}: TUMOR T={c1}/{t1}  NORMAL T={c2}/{t2}")
