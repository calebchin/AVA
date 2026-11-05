"""Debug v3: fetch reads overlapping ONLY the site base; print coordinates and bases."""
import sys, time
from collections import Counter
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
        n = len(reads)
        print(nm, "attempt", attempt, "n_reads_overlapping_site", n)
        if n == 0:
            time.sleep(5); continue
        bases = Counter(); lengths = Counter(); details = []
        for r in reads:
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
                continue
            pairs = dict(r.get_aligned_pairs(matches_only=True))
            q = pairs.get(POSL)
            if q is None:  # read overlaps window but not site (mate-side overlap)
                details.append(("overlap_only", r.reference_start, r.reference_end, len(r.query_sequence) if r.query_sequence else None, r.flag))
                continue
            bases[r.query_sequence[q]] += 1
            lengths[r.query_alignment_end - r.query_alignment_start]
            details.append(("covers", r.reference_start, r.reference_end, q - r.query_alignment_start, r.flag))
        print(nm, "bases:", dict(bases))
        for d in details[:12]:
            print("  ", d)
        return
    print(nm, "gave up")

run(bam_access.open_tumor, "TUMOR")
run(bam_access.open_normal, "NORMAL")