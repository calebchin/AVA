import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 20487031, "C", "T"  # 0-based POS for pysam

out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bf = opener()
    ref_nm, alt_nm = [], []
    ref_end_dist, alt_end_dist = [], []
    alt_positions = set()
    for r in bf.fetch(CHROM, POS, POS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # base at locus
        refpos = r.reference_start
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS:
                qpos = qp
                break
        if qpos is None:
            continue
        base = seq[qpos]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # distance from nearest read end (aligned portion)
        d = min(qpos, len(seq) - 1 - qpos)
        if base == REF:
            ref_nm.append(nm)
            ref_end_dist.append(d)
        elif base == ALT:
            alt_nm.append(nm)
            alt_end_dist.append(d)
            # surrounding window +/-5bp for neighboring mismatches among alt reads
    out[name] = {
        "ref_nm_median": statistics.median(ref_nm) if ref_nm else None,
        "ref_nm_mean": round(sum(x for x in ref_nm if x is not None) / max(1, sum(1 for x in ref_nm if x is not None)), 3) if ref_nm else None,
        "ref_nm_frac_ge2": round(sum(1 for x in ref_nm if x is not None and x >= 2) / max(1, sum(1 for x in ref_nm if x is not None)), 3) if ref_nm else None,
        "alt_nm": alt_nm,
        "alt_end_dist_all": alt_end_dist,
        "ref_end_dist_median": statistics.median(ref_end_dist) if ref_end_dist else None,
        "n_ref": len(ref_nm),
        "n_alt": len(alt_nm),
    }
    # alt reads: count mismatch positions within window +-10bp to look for co-occurring artifact pattern
    print(name, json.dumps(out[name]))

# context pileup: bases +/-10 bp around locus in tumor (to see adjacent variant cluster / artifact context)
bf = open_tumor()
from collections import Counter
ctx = {off: Counter() for off in range(-10, 11)}
for r in bf.fetch(CHROM, POS + ctx_start if False else POS - 10, POS + 11):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if POS - 10 <= rp <= POS + 10:
            off = rp - POS
            ctx[off][r.query_sequence[qp]] += 1
ctxout = {off: dict(c.most_common(3)) for off, c in sorted(ctx.items())}
print("tumor_context:", json.dumps(ctxout))
out["tumor_context_window"] = ctxout

with open(sys.argv[1], "w") as f:
    json.dump(out, f, indent=2)