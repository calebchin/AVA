"""Context check: local sequence motif around the site + where extra mismatches sit."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 75482455
POS1 = 75482456

def run(bam, label):
    print(f"== {label} ==")
    # consensus context from reads spanning POS1 +/-12
    counts = {d: collections.Counter() for d in range(-12, 13)}
    alt_ctx = []
    for col in bam.pileup("chr15", POS0 - 20, POS0 + 21, stepper="nofilter",
                          max_depth=1000, min_base_quality=0):
        d = col.reference_pos - POS0
        if d not in counts:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or pr.query_position is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            counts[d][b] += 1
        if abs(d) <= 12 and col.reference_pos == POS0:
            pass
        # capture +-6 context of any alt read
    cons = "".join(counts[d].most_common(1)[0][0] for d in range(-12, 13) if counts[d])
    print("consensus -12..+11:", cons, " (site char idx 12 =", cons[12], ")")
    # per-alt-read +-6 window context
    for col in bam.pileup("chr15", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000, min_base_quality=0):
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.is_secondary or a.is_supplementary:
                continue
            b = a.query_sequence[pr.query_position].upper()
            if b != "A":
                continue
            qp = pr.query_position
            lo, hi = max(0, qp - 6), min(len(a.query_sequence), qp + 7)
            print(f"  alt-read ctx: {a.query_name[-8:]} {a.query_sequence[lo:hi]} (qpos {qp})")

run(bam_access.open_tumor(), "TUMOR")
run(bam_access.open_normal(), "NORMAL")