import sys, os, json, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, POS0 = "chr4", 79326548, 79326547
REF, ALT = "A", "T"
out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    # 1) base composition at the site (all reads incl. non primary flagged out)
    counts = collections.Counter()
    strand_counts = collections.Counter()
    alt_reads = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        seq = r.query_sequence
        qual = r.query_qualities
        pos_in_read = POS0 - r.reference_start
        if pos_in_read < 0 or pos_in_read >= len(seq):
            idx = r.get_aligned_pairs(False)
            tgt = None
            for p, q in idx:
                if p == POS0:
                    tgt = q
                    break
            base = seq[tgt] if tgt is not None and tgt >= 0 else None
            bq = qual[tgt] if tgt is not None and tgt >= 0 else None
        else:
            base = seq[pos_in_read]
            bq = qual[pos_in_read] if qual else None
        if base is None:
            continue
        counts[base] += 1
        s = "+" if not r.is_reverse else "-"
        strand_counts[(base, s)] += 1
        if base == ALT:
            pairs = r.get_aligned_pairs(False)
            # count other mismatches in this read within window +-50
            mm = []
            for p, q in pairs:
                if p is None or q is None: continue
                if abs(p - POS0) > 50: continue
                # find read base
                rb = r.query_sequence[q]
                if rb != "N":
                    # check read position maps cleanly; approximate by comparing with cigar
                    mm.append((p + 1, rb))
            alt_reads.append({
                "name": r.query_name, "strand": s, "bq": bq, "mapq": r.mapping_quality,
                "start": r.reference_start, "end_dist_left": pos_in_read,
                "end_dist_right": len(r.query_sequence) - 1 - pos_in_read,
                "cigar": r.cigarstring,
                "mismatches_nearby_50bp": len([m for m in mm if m[1] != ALT]),
                "mismatch_positions_nearby": [m[0] for m in mm][:20],
            })
    # 2) error context: count any non-ref mismatches in 51bp window across all reads
    window_mm = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 25, POS0 + 26):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        for p, q in r.get_aligned_pairs(False):
            if p is None or q is None: continue
            if POS0 - 25 <= p <= POS0 + 25:
                rb = r.query_sequence[q]
                bq = r.query_qualities[q] if r.query_qualities else 0
                if rb not in ("N",) and bq > 20:
                    if p == POS0:
                        continue
                    window_mm[p + 1] += 1
    out[name] = {
        "site_base_counts": dict(counts),
        "base_strand": {f"{b}_{s}": c for (b, s), c in strand_counts.items()},
        "alt_reads": alt_reads,
        "other_mismatch_positions_in_51bp_window": dict(window_mm),
    }
    bam.close()

with open(os.path.join("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0276/custom_checks.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))