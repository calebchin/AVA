"""Custom derived features for VAR0038 chr8:112935314 G>A (v2, corrected).

Features:
  1. Tumor pileup across a +/-15bp window: depth and per-base counts, and the
     non-ref fraction at each offset (neighbor-mismatch / local-misalignment check).
  2. NM tag distribution: ALT reads vs REF reads (is alt-NM elevated vs background?).
  3. Cycle position (0-based offset from nearest read end) of the ALT base per alt read.
  4. Indel CIGAR ops overlapping the window.
  5. Normal recheck at the locus.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 112935314, "G", "A"
W = 15
P0 = POS - 1  # 0-based

out = {}
tum = open_tumor()

win_base = collections.defaultdict(collections.Counter)  # offset -> base -> n
indels = collections.Counter()
alt_nms, ref_nms = [], []
alt_enddist = []   # min(dist to read ends) for the locus base
locus_depth_primary = 0
locus_base_counts = collections.Counter()

for read in tum.fetch(CHROM, P0 - W, POS + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None:
        continue
    refpos = read.reference_start
    qidx = 0
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            lo, hi = refpos, refpos + l - 1
            a = max(P0 - W, lo); b = min(P0 + W, hi)
            if a <= b:
                qs = qidx + (a - lo)
                for i in range(b - a + 1):
                    off = (a + i) - P0
                    win_base[off][seq[qs + i]] += 1
            if lo <= P0 <= hi:
                qpos = qidx + (P0 - lo)
                base = seq[qpos]
                locus_base_counts[base] += 1
                if base == ALT:
                    qend_read = qidx + l  # not accurate, compute below properly
                if base == ALT:
                    d1 = qpos
                    d2 = read.query_length - 1 - qpos
                    alt_enddist.append(min(d1, d2))
                    try:
                        alt_nms.append(read.get_tag("NM"))
                    except KeyError:
                        alt_nms.append(None)
                elif base == REF:
                    try:
                        ref_nms.append(read.get_tag("NM"))
                    except KeyError:
                        ref_nms.append(None)
            refpos += l
            qidx += l
        elif op == 1:
            if P0 - W <= refpos <= P0 + W:
                indels[("ins", refpos - P0, seq[qidx:qidx+l])] += 1
            qidx += l
        elif op == 2:
            if P0 - W <= refpos <= P0 + W:
                indels[("del", refpos - P0, l)] += 1
            refpos += l
        elif op == 4:
            qidx += l
        elif op == 3:
            refpos += l

out["locus_base_counts_tumor"] = dict(locus_base_counts)
out["window"] = {}
for off in sorted(win_base):
    c = win_base[off]
    tot = sum(c.values())
    nonref = sum(v for k2, v in c.items() if k2 != REF)
    out["window"][str(off)] = {"depth": tot, "counts": dict(c),
                               "nonref_frac": round(nonref / tot, 4) if tot else None}

def nsum(xs):
    xs = [x for x in xs if x is not None]
    if not xs:
        return None
    xs.sort()
    return {"n": len(xs), "min": xs[0], "med": xs[len(xs) // 2], "max": xs[-1],
            "mean": round(sum(xs) / len(xs), 3),
            "dist": {str(v): xs.count(v) for v in sorted(set(xs))}}

out["nm_ref"] = nsum(ref_nms)
out["nm_alt"] = nsum(alt_nms)
out["nm_tag_missing_altogether"] = (len(ref_nms) == 0 and len(alt_nms) == 0)
ed = sorted(alt_enddist)
out["alt_enddist"] = {"n": len(ed), "vals": ed}
out["indels_window"] = [f"{k[0]}@{k[1]:+d} len={k[2]} x{n}" for k, n in sorted(indels.items())]

nrm = open_normal()
n_cnt = collections.Counter()
for read in nrm.fetch(CHROM, P0, POS):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None:
        continue
    for q, r in read.get_aligned_pairs():
        if q is not None and r is not None and r == P0:
            n_cnt[seq[q]] += 1
out["normal_locus_base_counts"] = dict(n_cnt)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0038/derived_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))