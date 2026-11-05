import sys, statistics
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 137684827, "A", "G"
p0 = POS - 1
WIN = 50

def per_base_mismatch_counts(bam):
    # count, per reference position in window, reads with a mismatch, split by base-at-locus
    mism_alt = Counter(); mism_ref = Counter(); cov_ref = 0; cov_alt = 0
    alt_other_seq = []
    ref_other = []
    for r in bam.fetch(CHROM, p0 - WIN, p0 + WIN):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        rseq = r.get_reference_sequence().upper()
        pairs = r.get_aligned_pairs(matches_only=True)
        off = None
        for qq, rr in pairs:
            if rr == p0:
                off = qq
                break
        if off is None:
            continue
        base = seq[off].upper()
        others = [(rr, seq[qq].upper()) for qq, rr in pairs
                  if qq is not None and rr is not None and qq != off and
                  (qq - off != 0) and rr != p0 and seq[qq].upper() != rseq[qq:qq+1]]
        if base == ALT:
            cov_alt += 1
            for rr, b in others:
                mism_alt[rr] += 1
            if others:
                alt_other_seq.append(others)
        elif base == REF:
            cov_ref += 1
            for rr, b in others:
                mism_ref[rr] += 1
            ref_other.append(others)
    return cov_ref, cov_alt, mism_ref, mism_alt, alt_other_seq

tf = open_tumor()
cov_ref, cov_alt, mism_ref, mism_alt, alt_other = per_base_mismatch_counts(tf)
print("ref-allele reads:", cov_ref, " alt-allele reads:", cov_alt)
print("\nmismatch counts per ref position (ref-allele reads), positions with >=2:")
for rr in sorted(mism_ref):
    if mism_ref[rr] >= 2:
        print(f"  {CHROM}:{rr+1}  alt-read-mism={mism_alt.get(rr,0)}  ref-read-mism={mism_ref[rr]} of {cov_ref}")
print("\nmismatch counts per ref position (alt-allele reads), positions with >=2:")
for rr in sorted(mism_alt):
    if mism_alt[rr] >= 2:
        print(f"  {CHROM}:{rr+1}  alt-read-mism={mism_alt[rr]} of {cov_alt}  ref-read-mism={mism_ref.get(rr,0)} of {cov_ref}")
print("\nsample alt-read mismatch detail:", alt_other[:8])