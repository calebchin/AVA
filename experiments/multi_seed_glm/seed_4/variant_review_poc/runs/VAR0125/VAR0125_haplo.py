# Get reference coords of the shared mismatch offsets on alt reads, then pileup those
# loci in TUMOR and NORMAL to see whether the whole haplotype is present/absent together.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr6"
VAR_POS0 = 155025113


def alt_read_pairs(bam):
    for col in bam.pileup(CHROM, VAR_POS0, VAR_POS0 + 1, truncate=True,
                          stepper="nofilter", max_depth=1000000,
                          min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != VAR_POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or not aln.query_sequence:
                continue
            if aln.query_sequence[q].upper() != "T":
                continue
            yield aln, q


coords = None
for aln, q in alt_read_pairs(open_tumor()):
    if aln.query_length == 151:
        pairs = aln.get_aligned_pairs()  # 2-tuples
        c = {qq - q: rr for qq, rr in pairs if qq is not None and rr is not None}
        coords = {off: c.get(off) for off in (-1, 24, 53)}
        print("1-based ref coords for offsets -1/+24/+53:",
              {k: (v + 1 if v is not None else None) for k, v in coords.items()})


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
            qq = pr.query_position
            if qq is None or aln.query_sequence is None:
                counts["del"] = counts.get("del", 0) + 1
                continue
            counts[aln.query_sequence[qq].upper()] = counts.get(aln.query_sequence[qq].upper(), 0) + 1
    return counts

if coords:
    for off in (-1, 24, 53):
        c1 = coords[off]
        if c1 is None:
            continue
        ref = None
        t = pileup_counts(open_tumor(), c1)
        n = pileup_counts(open_normal(), c1)
        print(f"offset {off:+d}: ref pos {(c1, c1 + 1)} tumor={t} normal={n}")