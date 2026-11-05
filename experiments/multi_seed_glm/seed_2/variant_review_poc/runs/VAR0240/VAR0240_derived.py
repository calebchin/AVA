"""VAR0240 custom derived features.

Modified copy of the shared extractor's approach (does NOT modify the shared script).
Uses bam_access.open_tumor()/open_normal() only. Question: are low base-quality
(BQ<=12) base calls, specifically G miscalls, common at/near this locus? If yes,
the two tumor + one normal 'G' observations at BQ=11 look like routine low-quality
noise rather than a rare true allele.

Output: VAR0240_derived.json
"""
import json
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM = "chr10"
POS = 130438461  # 1-based
WIN = 30  # window: POS-WIN .. POS+WIN (1-based, inclusive)


def scan(bam):
    low_by_base = {"A": 0, "C": 0, "G": 0, "T": 0}
    total_calls = 0
    alt_site_lowG = 0
    sites_with_lowG = set()
    for p in bam.pileup(CHROM, POS - 1 - WIN, POS - 1 + WIN + 1, truncate=True,
                        stepper="nofilter", min_base_quality=0, max_depth=1_000_000,
                        ignore_overlaps=False):
        for rd in p.pileups:
            if rd.is_del or rd.is_refskip:
                continue
            q = rd.alignment.query_qualities[rd.query_position]
            b = rd.alignment.query_sequence[rd.query_position]
            total_calls += 1
            if q <= 12:
                low_by_base[b] = low_by_base.get(b, 0) + 1
                sites_with_lowG.add((p.reference_pos + 1, b))
                if p.reference_pos + 1 == POS:
                    alt_site_lowG += 1
    return {
        "total_calls": total_calls,
        "lowBQ12_by_base": low_by_base,
        "lowBQ_fraction": round(sum(low_by_base.values()) / max(total_calls, 1), 5),
    }


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    out = {"tumor": scan(bt), "normal": scan(bn)}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0240/VAR0240_derived.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()