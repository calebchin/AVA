#!/usr/bin/env python
"""VAR0110 custom extractor (copy-and-extend of shared extract_pileup_features.py).

Changes vs shared script (run from scripts/ dir, not modified there):
- adds ref-read end-distance distribution and read-length stats for comparison
  with alt reads (end-clustering must be judged against the ref background);
- lists fragment start positions of duplicate alt reads;
- adds binomial p for alt-within-30bp-of-end under a uniform read-length model;
- prints a summary; writes derived block into the same evidence.json.
"""
import json, math, sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 84891109, "G", "C"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0110/evidence.json"

def main():
    ev = json.load(open(OUT))
    derived = {}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        ref_end, ref_len, dup_starts = [], Counter(), []
        for r in bam.fetch(CHROM, POS - 1, POS):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            ref_len[len(r.seq)] += 1
            pos = r.get_reference_positions()
            if pos and POS - 1 in pos:
                i = pos.index(POS - 1)
                ref_end.append(min(i, len(r.seq) - 1 - i))
        bam.close()
        # duplicate alt-read fragment starts come from the shared extractor output
        alt_rows = ev[label]["alt_read_table"]
        starts = Counter(x["ref_start"] for x in alt_rows)
        dup_starts = [s for s, c in starts.items() if c > 1]
        mode_len = ref_len.most_common(1)[0][0] if ref_len else 0
        k30 = sum(1 for d in ref_end and [x["end_dist"] for x in alt_rows] or [] if d <= 30)
        # uniform model: P(min-end-dist <= 30) ~ (2*30)/(L-1) for read length L
        p_unif = (2 * 30 + 1) / max(mode_len - 1, 1)
        n = len(alt_rows)
        k = sum(1 for x in alt_rows if x["end_dist"] <= 30)
        # one-sided log-sum binomial tail
        if n:
            def binom_tail(n, k, p):
                tot = 0.0
                for i in range(k, n + 1):
                    logc = math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                    tot += math.exp(logc + i * math.log(p) + (n - i) * math.log(1 - p))
                return min(tot, 1.0)
            tail = binom_tail(n, k, p_unif)
        else:
            tail = None
        derived[label] = {
            "ref_read_lengths": dict(ref_len),
            "ref_end_dist_median": sorted(ref_end)[len(ref_end) // 2] if ref_end else None,
            "ref_within_30bp_of_end_frac": (sum(1 for d in ref_end if d <= 30) / len(ref_end)) if ref_end else None,
            "alt_reads": n,
            "alt_within_30bp": k,
            "expected_within_30bp_uniform": round(n * p_unif, 2) if n else None,
            "binom_p_end30_uniform": tail,
            "alt_dup_fragment_starts": dup_starts,
            "alt_start_repeats": dict(Counter(starts.values())),
        }
    # compare alt vs ref end-distance distributions (KS-like gap)
    ev["custom_derived"] = {"pos": POS, "ref": REF, "alt": ALT, "samples": derived}
    json.dump(ev, open(OUT, "w"), indent=1)
    for label, dd in derived.items():
        print(label, json.dumps(dd))

if __name__ == "__main__":
    main()