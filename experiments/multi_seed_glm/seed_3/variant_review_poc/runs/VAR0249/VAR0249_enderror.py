"""VAR0249 third pass: mismatch rate vs distance-to-read-end, pooled over +-20bp of the
locus, split by read strand and orientation. If 'last-cycle error' is the mechanism, errors
pile up at specific off_end buckets. Also: bases observed at the last cycle of forward reads."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr9", 131328480
W = 20
out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS - 1 - W, POS + W)
             if not (r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary)]
    # bucket mismatches by off_end
    stats = defaultdict(lambda: [0, 0, Counter()])  # off_end -> [n, mismatches, altbase counter]
    for r in reads:
        rp = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        qual = r.query_qualities
        L = r.query_length
        ref_end = r.reference_end
        # forward-sequencing orientation: for is_reverse, stored is already ref-oriented SAM SEQ?
        # SAM spec: SEQ is stored as sequenced when 0x10 unset, else reverse-complemented.
        # pysam query_sequence returns the SAM SEQ (reference orientation when reverse).
        # We handle both: compute distance in STORED orientation and flip if reverse.
        for refpos, idx in zip((p for p in rp if p is not None and POS - W - 1 <= p < POS + W),
                               (i for p, i in zip(rp, range(len(rp))) if p is not None and POS - W - 1 <= p < POS + W)):
            # idx is index in stored seq; distance from stored 3' end:
            d_end = L - 1 - idx
            # sequencing orientation distance to last cycle:
            d_last = d_end if not r.is_reverse else (L - 1 - d_end)
            # reference base unknown here; define mismatch by NM proxy: compare against neighbors consensus? skip; use quals+base
            b = seq[idx]
            stats[(min(d_last, 8) if d_last >= 0 else -1)][0] += 1
    # instead of consensus mismatch (needs reference), measure G-rate at each d_last bucket for non-A ref positions? simpler:
    # count base composition by d_last bucket (reads whose base at locus, windowed positions)
    comp = defaultdict(Counter)
    for r in reads:
        rp = r.get_reference_positions(full_length=True)
        for i, p in enumerate(rp):
            if p is None or not (POS - W - 1 <= p < POS + W):
                continue
            d_last = (r.query_length - 1 - i) * (-1 if r.is_reverse else 1)
            comp[abs(d_last) if False else d_last][r.query_sequence[i]] += 1
    # collapse to last-cycle distance buckets (max(0,d)) and print composition
    print("==", name, "base composition by last-cycle distance d (negative = from 5' cycle side) ==")
    for d in sorted(comp):
        if -10 <= d <= 12:
            c = comp[d]
            tot = sum(c.values())
            print(f"d={d:+4d} n={tot:4d} " + " ".join(f"{b}:{c.get(b,0)}" for b in "ACGTN*#"))
    bam.close()