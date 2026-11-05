import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 31087591
bam = bam_access.open_tumor()
aln = next(bam.fetch("chr5", POS0, POS0+1))
print("ref_start", aln.reference_start, "cigar", aln.cigarstring)
pairs = aln.get_aligned_pairs()
print("first pair", pairs[0], "len", len(pairs))
# a mid-read pair:
print(pairs[len(pairs)//2])
print("any pair with rpos in window:", [p for p,q in pairs if p is not None and POS0-5 <= p <= POS0+5])
