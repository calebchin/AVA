import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr3", 116128879
pos0 = POS - 1
W = 60

out = {"window_pileup": {}, "tumor_nonref_positions": [], "normal_nonref_positions": []}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    af = opener()
    col_counts = {}
    nonref = []
    for p in af.pileup(CHROM, pos0 - W, pos0 + W + 1, stepper="nofilter", min_baseq=0, min_mq=0):
        ref_b = None
        counts = collections.Counter()
        n = 0
        for r in p.pileups:
            if r.is_refskip or r.is_del:
                counts["DEL/REFSKIP"] += 1
                n += 1
                continue
            a = r.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            q = a.query_sequence[r.query_position] if r.query_position is not None else None
            bq = a.query_qualities[r.query_position] if r.query_position is not None else 0
            counts[q] += 1
            n += 1
        col_counts[p.reference_pos + 1] = {k: v for k, v in counts.most_common(6)} | {"__n": n}
        if p.reference_pos + 1 != POS and n >= 5:
            for b, c in counts.items():
                if b in ("DEL/REFSKIP", None) or c == 0:
                    continue
    out["window_pileup"][name] = {str(k): v for k, v in sorted(col_counts.items())}
    af.close()

# summarize: for each sample, positions where a non-major allele exceeds 20%
def summarize(name):
    res = []
    for pos1, counts in out["window_pileup"][name].items():
        n = counts.get("__n", 0)
        if n < 5:
            continue
        items = [(k, v) for k, v in counts.items() if k not in ("__n",) and v > 0]
        items.sort(key=lambda x: -x[1])
        if not items:
            continue
        major = items[0]
        for k, v in items[1:]:
            if v / n >= 0.15:
                res.append((int(pos1), major[0], major[1], k, v, n))
    return res

out["tumor_imbalanced"] = summarize("tumor")
out["normal_imbalanced"] = summarize("normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0329/window_check.json", "w") as f:
    json.dump(out, f, indent=1)

print("TUMOR position-of-interest context +/-60bp:")
for pos1 in sorted(int(p) for p in out["window_pileup"]["tumor"]):
    c = out["window_pileup"]["tumor"][str(pos1)]
    print(pos1, c)
print()
print("TUMOR imbalanced positions (minor>=15%):", out["tumor_imbalanced"])
print("NORMAL imbalanced positions (minor>=15%):", out["normal_imbalanced"])
