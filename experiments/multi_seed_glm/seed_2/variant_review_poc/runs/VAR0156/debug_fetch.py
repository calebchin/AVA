"""Debug: fetch and print basic read stats for a small region around the locus."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POSL = 158420231
def run(open_fn, nm):
    for attempt in range(15):
        try:
            bam = open_fn()
            reads = list(bam.fetch("chr5", POSL - 60, POSL + 60))
            print(nm, "attempt", attempt, "n_reads", len(reads))
            if reads:
                for r in reads[:6]:
                    pairs = dict(r.get_aligned_pairs(matches_only=True))
                    b = pairs.get(POSL)
                    print("  flag=%d rev=%s refstart=%d base=%s" % (r.flag, r.is_reverse, r.reference_start, None if b is None else r.query_sequence[b]))
                return
        except Exception as e:
            print(nm, "attempt", attempt, "err", repr(e)[:100])
            import time; time.sleep(3)
    print(nm, "gave up")

run(bam_access.open_tumor, "TUMOR")
run(bam_access.open_normal, "NORMAL")