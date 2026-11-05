import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 23941274
bt = bam_access.open_tumor()

def has_xa(a):
    return a.has_tag("XA")

# ref reads at site: XA tags / mapq
ref_reads = []
for a in bt.fetch("chr22", POS0, POS0+1):
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            if a.query_sequence[qs].upper() == "G": ref_reads.append(a)
            break
n_xa = sum(1 for a in ref_reads if has_xa(a))
print(f"REF reads at site: n={len(ref_reads)}, with XA alt hit = {n_xa}")
xa_chroms = collections.Counter()
for a in ref_reads:
    if has_xa(a):
        for x in a.get_tag("XA").split(";"):
            if x: xa_chroms[x.split(",")[0]] += 1
print("ref XA chroms:", dict(xa_chroms))

# alt-read XA positions
print("\nALT read XA entries:")
for a in [a for a in bt.fetch("chr22", POS0, POS0+1)]:
    pass
