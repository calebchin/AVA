import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr8", 132115985  # 1-based
p0 = pos - 1  # 0-based

def profile(handle, label):
    # per-position mismatch counts across +/-60bp, and base composition at alt-read neighbors
    win = 60
    counts = {}
    for col in range(p0 - win, p0 + win + 1):
        counts[col] = Counter()
    start_ok = 0
    for r in handle.fetch(chrom, p0 - win, p0 + win + 1):
        if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos is None or qpos is None:
                continue
            if p0 - win <= refpos <= p0 + win:
                b = r.query_sequence[qpos]
                counts[refpos][b] += 1
    return counts

res = {}
with open_tumor() as t, open_normal() as n:
    tc = profile(t, "tumor")
    nc = profile(n, "normal")
    # reference base per position inferred from normal majority
    rows = []
    for col in sorted(tc):
        if col == p0:
            continue
        refb = nc[col].most_common(1)[0][0]
        tot = sum(tc[col].values())
        mism = sum(v for b, v in tc[col].items() if b != refb)
        rows.append((col + 1, refb, tot, mism, round(mism / tot, 3) if tot else 0))
    # positions with high mismatch fraction (potential context artifacts)
    hot = [r for r in rows if r[2] >= 50 and r[4] >= 0.05]
    res["high_mismatch_positions_tumor"] = hot[:20]
    # local context string around the variant (normal consensus)
    ctx = "".join(nc[c].most_common(1)[0][0] if nc[c] else "N" for c in range(p0 - 10, p0 + 11))
    res["context_minus10_plus10"] = ctx
    # alt read neighbor-mismatch stats: fraction of alt reads whose mismatches all = variant
print(json.dumps(res))
