import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 13849848
ZERO = POS - 1  # 0-based

def check(handle, label):
    ref_nm, alt_nm = collections.Counter(), collections.Counter()
    other = collections.Counter()
    for r in handle.fetch(CHROM, ZERO - 50, ZERO + 50):
        if r.is_secondary or r.is_supplementary or r.is_duplicate is True and False:
            continue
        if r.mapping_quality == 0:
            continue
        # base at locus
        qpos = r.query_alignment_start
        seq = r.query_sequence
        qual = r.query_qualities
        # simpler: use get_aligned_pairs
        base = None
        bq = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == ZERO:
                base = seq[qp]
                bq = qual[qp]
                break
        if base is None:
            continue
        if base == "C":
            ref_nm[r.get_tag("NM") if r.has_tag("NM") else -1] += 1
        elif base == "G":
            alt_nm[r.get_tag("NM") if r.has_tag("NM") else -1] += 1
        else:
            other[base] += 1
    print(label, "ref_NM:", dict(sorted(ref_nm.items())), "alt_NM:", dict(sorted(alt_nm.items())), "other:", dict(other))

check(open_tumor(), "TUMOR")
check(open_normal(), "NORMAL")

# mismatches along alt reads in a +/-30bp window (other errors on the same reads)
for handle, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    print("== %s alt-read window mismatch profile ==" % label)
    for r in handle.fetch(CHROM, ZERO - 30, ZERO + 30):
        if r.is_secondary or r.is_supplementary:
            continue
        pairs = dict((rp, r.query_sequence[qp]) for qp, rp in r.get_aligned_pairs(matches_only=True))
        if ZERO not in pairs or pairs[ZERO] != "G":
            continue
        ref_nm = r.get_tag("NM") if r.has_tag("NM") else -1
        print("  start=%d strand=%s NM=%d qual@site=%d" % (r.reference_start, "+" if not r.is_reverse else "-", ref_nm, r.query_qualities[pairs and [qp for qp, rp in r.get_aligned_pairs(matches_only=True) if rp == ZERO][0]] if True else -1))
