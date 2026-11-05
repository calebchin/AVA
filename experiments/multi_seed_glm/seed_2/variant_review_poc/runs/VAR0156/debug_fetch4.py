"""Debug v4: print CIGAR and aligned pairs for reads at the site."""
import sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POSL = 158420231

def run(open_fn, nm):
    for attempt in range(20):
        try:
            bam = open_fn()
            reads = list(bam.fetch("chr5", POSL, POSL + 1))
        except Exception as e:
            print(nm, "attempt", attempt, "err", repr(e)[:80]); time.sleep(5); continue
        shown = 0
        for r in reads:
            if shown >= 4: break
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
                continue
            if POSL < r.reference_start or (r.reference_end is not None and POSL >= r.reference_end):
                continue
            shown += 1
            print(nm, "flag=%d rev=%s start=%d end=%s len=%d" % (r.flag, r.is_reverse, r.reference_start, r.reference_end, len(r.query_sequence) if r.query_sequence else None))
            print("   cigar:", r.cigarstring)
            ap = r.get_aligned_pairs(matches_only=True)
            print("   n_aligned_pairs:", len(ap), "first:", ap[:2])
            # query positions covering POSL should be ~ (POSL - start) if only M ops
            q0 = POSL - r.reference_start
            if 0 <= q0 < (len(r.query_sequence) or 0):
                print("   naive query pos %d base: %s qual %s" % (q0, r.query_sequence[q0], r.query_qualities[q0] if r.query_qualities else None))
        if shown:
            return
        print(nm, "attempt", attempt, "no covering reads among", len(reads))
        time.sleep(5)

run(bam_access.open_tumor, "TUMOR")
run(bam_access.open_normal, "NORMAL")