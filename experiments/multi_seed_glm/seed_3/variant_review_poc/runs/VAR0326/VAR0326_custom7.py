import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos = "chr7", 115563236
p0 = pos - 1

t = open_tumor()
for read in t.fetch(chrom, p0, p0+1):
    seq = read.query_sequence
    if seq is None: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == p0:
            if seq[qp] == "T":
                print("T-read:", read.query_name, "flag=", read.flag,
                      "dup=", read.is_duplicate, "sec=", read.is_secondary,
                      "start=", read.reference_start, "NM=", read.get_tag("NM"),
                      "baseQ@pos=", read.query_qualities[qp])
            break
t.close()

# also check the +1 position (adjacent T) across tumor/normal: any other reads with T at p0+1?
for name, h in (("TUMOR", open_tumor()), ("NORMAL", None)):
    pass
tn = open_tumor()
tnm = open_normal()
import pysam
for label, fh in (("tumor", tn), ("normal", tnm)):
    cnt = 0
    for read in fh.fetch(chrom, p0+1, p0+2):
        if read.is_secondary or read.is_supplementary or read.is_duplicate: continue
        if read.mapping_quality < 20: continue
        seq = read.query_sequence
        if seq is None: continue
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == p0+1:
                if seq[qp] == "T": cnt += 1
                break
    print(f"{label}: reads with T at p0+1 (115563237): {cnt}")
tn.close(); tnm.close()
