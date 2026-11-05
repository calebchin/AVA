# Inspect the linked-mismatch positions on VAR0125 alt reads: bases + pileup support
# at the variant, at -1 (155025113 1-based? i.e. pos0-1) and nearby, in BOTH samples.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr6"
VAR_POS0 = 155025113           # 0-based for C>T at 1-based 155025114


def pileup_counts(bam, pos0):
    counts = {}
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                counts["del/skip"] = counts.get("del/skip", 0) + 1
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
    return counts


# 1) what bases do the alt reads carry at their other mismatch offsets?
for col in open_tumor().pileup(CHROM, VAR_POS0, VAR_POS0 + 1, truncate=True,
                               stepper="nofilter", max_depth=1000000,
                               min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != VAR_POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        q = pr.query_position
        if q is None:
            continue
        if aln.query_sequence[q].upper() != "T":
            continue
        extra = {}
        for qq, rr, b in aln.get_aligned_pairs(with_seq=True):
            if qq is None or rr is None or b is None:
                continue
            qb = aln.query_sequence[qq].upper()
            if qb != b.upper():
                off = qq - q
                if off != 0:
                    extra[off] = (qb + ">" + b.upper(), int(aln.query_qualities[qq]) if aln.query_qualities else None)
        print(aln.is_reverse * "-read" or "+read", "alt@q", q, "readlen", aln.query_length, "other mism:", extra)

# 2) pileup at the adjacent (-1) locus and at the +24/+53 spots, tumor & normal
for name, bam in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    # +24/+53 are query-offsets; reference positions differ per read length, but the
    # shared offsets suggest shared reference bases -- find them via first alt read
    pass

# find the reference coordinates of the shared +24/+53 mismatches from a long alt read
for col in open_tumor().pileup(CHROM, VAR_POS0, VAR_POS0 + 1, truncate=True,
                               stepper="nofilter", max_depth=1000000,
                               min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != VAR_POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_sequence and pr.query_position is not None and aln.query_sequence[pr.query_position].upper() == "T" and aln.query_length == 151:
            coords = {qq - pr.query_position: rr for qq, rr, _ in aln.get_aligned_pairs() if qq is not None and rr is not None}
            print("ref coords of shared offsets:", {off: coords[off] for off in (-1, 24, 53) if off in coords})