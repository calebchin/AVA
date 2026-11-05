"""VAR0234 supplemental read-level check (agent copy, run in agent dir).

Checks at chr8:138275486 A>T:
 1. reference base identity
 2. extra mismatches within +/-30bp on alt vs ref reads (misalignment signature)
Writes VAR0234_context_check.json.
"""
import sys, json, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0 = "chr8", 138275486 - 1
WIN = 30

out = {"variant_id": "VAR0234", "chrom": CHROM, "pos1": POS0 + 1, "window": WIN}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    ref_base_obs = set()
    counts = {"alt": [], "ref": []}
    for p in bam.fetch(CHROM, POS0 - 50, POS0 + 50):
        if p.is_unmapped or p.is_secondary or p.is_supplementary or p.is_duplicate:
            continue
        pairs = p.get_aligned_pairs(with_seq=True)
        idx_at = [q for (q, r, s) in pairs if r == POS0 and q is not None]
        if not idx_at:
            continue
        qidx = idx_at[0]
        base = p.query_sequence[qidx].upper()
        refb = [s.upper() for (q, r, s) in pairs if r == POS0 and s is not None]
        if refb:
            ref_base_obs.add(refb[0])
        key = "alt" if base == "T" else ("ref" if base == "A" else "other")
        if key not in counts:
            continue
        mism = []
        for (q, r, s) in pairs:
            if q is None or r is None or s is None:
                continue
            if POS0 - WIN <= r <= POS0 + WIN and q < len(p.query_sequence):
                if p.query_sequence[q].upper() != s.upper() and r != POS0:
                    mism.append({"refpos": r + 1, "ref": s.upper(), "read": p.query_sequence[q].upper(),
                                 "bq": int(p.query_qualities[q])})
        cig = p.cigartuples or []
        counts[key].append({
            "n_extra_mism": len(mism),
            "mism": mism,
            "read_len": p.query_length,
            "alt_read_len": p.query_length,
            "indel_ops_near": sum(1 for (op, l) in cig if op in (1, 2)),
        })
    out[name] = {
        "ref_base_observed": sorted(ref_base_obs),
        "n_alt": len(counts["alt"]), "n_ref": len(counts["ref"]),
        "n_other": len(counts.get("other", [])),
        "alt_reads_with_extra_mism": sum(1 for d in counts["alt"] if d["n_extra_mism"] > 0),
        "ref_reads_with_extra_mism": sum(1 for d in counts["ref"] if d["n_extra_mism"] > 0),
        "alt_read_lengths": sorted({d["read_len"] for d in counts["alt"]}) if counts["alt"] else None,
        "alt_extra_mism_examples": [d for d in counts["alt"] if d["n_extra_mism"] > 0][:6],
        "ref_extra_mism_median": (sorted(d["n_extra_mism"] for d in counts["ref"])
                                  [len(counts["ref"]) // 2] if counts["ref"] else None),
    }
    bam.close()

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0234_context_check.json")
with open(path, "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))