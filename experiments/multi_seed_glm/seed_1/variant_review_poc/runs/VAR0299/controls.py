#!/usr/bin/env python
"""VAR0299 controls: among REF reads at the site (tumor+normal),
READ2 fraction, and strand-aware sidedness of the site within the read
(distance to ref-forward left vs right alignment edge)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 44185002
P0 = POS - 1
REF, ALT = "T", "A"


def sided(aln, qpos):
    """distance from ref-forward left and right alignment edges, in aligned bases"""
    # walk CIGAR from reference_start to the column
    left = 0
    refpos = aln.reference_start
    dist_left = None
    for op, l in (aln.cigartuples or []):
        if op in (0, 2, 3, 7, 8):  # consumes reference
            if refpos <= P0 < refpos + l and op in (0, 7, 8):
                dist_left = left  # bases consumed already on this read
                break
            if op in (0, 2, 3, 7, 8):
                refpos += l
            left += l
        elif op in (1, 4, 5):  # consumes query
            left += l
    if dist_left is None:
        return None, None
    total_aln = sum(l for op, l in (aln.cigartuples or []) if op in (0, 1, 2, 3, 4, 5, 7, 8))
    return dist_left, total_aln - left - 1 - 0  # bases after the column


def collect(bam, label):
    alt_reads, ref_reads = [], []
    for col in bam.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != P0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = aln.query_qualities[pr.query_position] if aln.query_qualities is not None else None
            rec = dict(name=aln.query_name, base=b, bq=bq, mapq=aln.mapping_quality,
                       rev=aln.is_reverse, read2=bool(aln.is_read2),
                       left=sided(aln, pr.query_position))
            (alt_reads if b == ALT else ref_reads).append(rec)
    for lab, rs in (("ALT", alt_reads), ("REF", ref_reads)):
        n = len(rs)
        r2 = sum(1 for r in rs if r["read2"])
        print(f"{label} {lab}: n={n} READ2={r2} ({r2/n:.2f})" if n else f"{label} {lab}: n=0")
        if lab == "ALT" and n:
            for r in rs:
                print("   ", r["name"], "base", r["base"], "bq", r["bq"], "mq", r["mapq"],
                      "strand", "-" if r["rev"] else "+",
                      "read2", r["read2"], "left_dist,right_dist", r["left"])
        else:
            # distribution of min-side and right-side distances for ref reads
            mins = [min(r["left"][0], r["left"][1]) for r in rs if r["left"][0] is not None]
            rights = [r["left"][1] for r in rs if r["left"][0] is not None]
            if mins:
                b = sorted(mins)
                print(f"    REF min-side dist: med={b[len(b)//2]} <=12:{sum(1 for x in b if x<=12)}/{len(b)}")
                b2 = sorted(rights)
                print(f"    REF right-side dist: med={b2[len(b2)//2]} <=12:{sum(1 for x in b2 if x<=12)}/{len(b2)}")


for opener, lab in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    b = opener()
    collect(b, lab)
    b.close()