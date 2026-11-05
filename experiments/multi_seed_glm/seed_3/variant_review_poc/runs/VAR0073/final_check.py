import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

def bq_at(bam, name, ref0, targets):
    out = []
    for col in bam.pileup("chr15", ref0, ref0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence or ""
            q = pr.query_position
            if q is None or q >= len(seq):
                continue
            b = seq[q].upper()
            if b in targets:
                bq = aln.query_qualities[q] if aln.query_qualities else None
                out.append((b, bq, '-' if aln.is_reverse else '+', aln.reference_start))
    print(f"{name} {ref0+1} {targets}: {sorted(out, key=lambda t: str(t))}")

# extra mismatches carried by alt reads (1-based -> 0-based)
t = bam_access.open_tumor()
n = bam_access.open_normal()
bq_at(t, "TUMOR", 70449446, ("A",))   # read1 G>A
bq_at(t, "TUMOR", 70449447, ("A",))   # both tumor reads G>A
bq_at(t, "TUMOR", 70449448, ("A",))   # both tumor reads T>A
bq_at(t, "TUMOR", 70449442, ("A",))   # read2 G>A
bq_at(n, "NORMAL", 70449436, ("G",))  # normal read T>G
bq_at(n, "NORMAL", 70449448, ("G",))  # normal read T>G
# variant base BQs again
bq_at(t, "TUMOR", 70449439, ("G",))
bq_at(n, "NORMAL", 70449439, ("G",))
