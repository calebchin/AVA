import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 137684827, "A", "G"
p0 = POS - 1  # 0-based

def collect(bam):
    ref_nm, alt_nm = [], []
    alt_offsets = []  # offset of alt base from read start position per read
    alt_profiles = []  # set of mismatched reference offsets relative to locus
    for r in bam.fetch(CHROM, p0 - 1, p0 + 1):
        if r.is_unmapped or r.mapping_quality == 0 and False:
            pass
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        rseq = r.get_reference_sequence().upper()
        pairs = r.get_aligned_pairs(matches_only=True)
        # find read offset covering POS
        off = None
        for qq, rr in pairs:
            if rr == p0:
                off = qq
                break
        if off is None:
            continue
        base = seq[off]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if base == ALT:
            rel = [qq - off for qq, rr in pairs
                   if qq is not None and qq != off and seq[qq].upper() != rseq[qq:qq+1]]
            alt_nm.append(nm)
            alt_offsets.append(off)
            alt_profiles.append((sorted(rel), off, r.query_name))
        elif base == REF:
            ref_nm.append(nm)
    return ref_nm, alt_nm, alt_offsets, alt_profiles

tf = open_tumor()
ref_nm, alt_nm, alt_off, alt_prof = collect(tf)
print("TUMOR ref-read NM:", sorted(x for x in ref_nm if x is not None))
print("TUMOR alt-read NM:", sorted(x for x in alt_nm if x is not None))
ref_vals = [x for x in ref_nm if x is not None]
print("ref NM mean/med:", statistics.mean(ref_vals), statistics.median(ref_vals))
print("alt read offsets:", alt_off)
for rel, off, name in alt_prof:
    print("  alt read", name, "off", off, "other mismatch refs(rel)", rel)