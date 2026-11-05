import sys, json, math
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 86834577, "C", "A"
out = {}

for label, handle in (("tumor", open_tumor()), ("normal", open_normal())):
    ref_end_dist, readlen, starts_all, ctx = [], Counter(), Counter(), {}

    # gather base observations in a +/- 6bp window for context (neighbors)
    win = 12  # half-window for context scan
    win_alt = Counter()
    for r in handle.fetch(CHROM, POS - 1 - 6, POS - 1 + 7):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq, qual, cig = r.query_sequence, r.query_qualities, r.cigarstring
        readlen[len(r.query_sequence)] += 1
        starts_all[r.reference_start] += 1
        alen = r.reference_end - r.reference_start
        # end distance to nearer end (0-based coords)
        d = min(POS - 1 - r.reference_start, r.reference_end - 1 - (POS - 1))
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if abs(refpos - (POS - 1)) <= 6:
                b = seq[qpos]
                if b not in "ACGTN":
                    continue
                win_alt[refpos - (POS - 1) + 6] += (b, qual[qpos]) if False else 0
        if seq:
            # find query index aligned to POS
            for qpos, refpos in r.get_aligned_pairs(matches_only=True):
                if refpos == POS - 1:
                    ref_end_dist.append(d)
                    ctx.setdefault("bases", Counter())[seq[qpos]] += 1
                    ctx.setdefault("quals", []).append(qual[qpos])
    out[label] = {
        "read_lengths": dict(readlen),
        "ref_end_dist_median": sorted(ref_end_dist)[len(ref_end_dist)//2] if ref_end_dist else None,
        "ref_end_dist_minmax": [min(ref_end_dist), max(ref_end_dist)] if ref_end_dist else None,
        "ref_within_30": sum(1 for d in ref_end_dist if d <= 30) if ref_end_dist else 0,
        "ref_within_30_frac": round(sum(1 for d in ref_end_dist if d <= 30)/len(ref_end_dist), 3) if ref_end_dist else None,
        "distinct_starts_all": len(starts_all),
        "observed_bases_at_pos": dict(ctx.get("bases", {})),

        "mean_qual_at_pos": round(sum(ctx.get("quals", [0]))/len(ctx.get("quals", [0])), 2) if ctx.get("quals") else None,
    }
    handle.close()

print(json.dumps(out, indent=2))