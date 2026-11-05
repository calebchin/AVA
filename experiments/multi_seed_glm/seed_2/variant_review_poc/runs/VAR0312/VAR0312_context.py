"""Custom per-read view for VAR0312: locate every mismatch in the 4 alt-carrying
reads and summarize the local C>T context. Uses only the alignment files, via the
shared read-only helper (task-sanctioned)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

POS0 = 81846098 - 1
CHROM = "chr14"


def mismatches(aln, lo, hi):
    out = []
    ref = aln.get_reference_sequence()
    if not ref:
        return out
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out
    for rpos, qpos in pairs:
        if lo <= rpos <= hi:
            rb = ref[rpos].upper()
            qb = aln.query_sequence[qpos].upper()
            if rb != qb:
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                out.append(dict(rpos=rpos + 1, ref=rb, alt=qb, bq=bq,
                                readpos=qpos, qlen=len(aln.query_sequence)))
    return out


for name, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    print(f"=== {name} ===")
    col_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        col_reads = [pr.alignment for pr in col.pileups]
    alts = [a for a in col_reads
            if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)
            and a.query_sequence and any(True for _ in [1])]
    altbase = []
    for a in col_reads:
        if a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        for prq, pr in [(0, a)]:
            pass
        # resolve base at the site
        for col2 in (None,):
            pass
    # recompute base directly via pileup columns already collected
    altbase = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            dup = a.is_duplicate
            if b == "T":
                tag = f"{a.query_name} dup={dup} rev={a.is_reverse} mapq={a.mapping_quality} start={a.reference_start+1}"
                mm = mismatches(a, a.reference_start, a.reference_end or 0)
                print(tag)
                for m in mm:
                    print("   mm:", m)
    bam.close()