"""Custom extra diagnostics for VAR0026 (chr3:135059392 C>A).

1) Per-alt-read extras: count mismatches other than the variant itself
   (via get_aligned_pairs(with_seq=True)) and their base qualities.
2) Window pileup 135059392 +/-15: per-position non-ref base counts in
   tumor and normal, to see whether the alt reads also carry local
   'mistache' noise (a misalignment signature) or whether nearby
   positions look like normal sequencing noise.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 135059392          # 1-based
POS0 = POS - 1           # 0-based
WIN = 15

extra = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    # --- per-base window counts ---
    win_counts = {}
    for pcol in bam.pileup("chr3", POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                           min_base_quality=0, max_depth=10000):
        refpos = pcol.reference_pos + 1
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "del": 0, "total": 0}
        for pr in pcol.pileups:
            if pr.is_del or pr.is_refskip:
                counts["del"] += 1
                counts["total"] += 1
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            counts[b] += 1
            counts["total"] += 1
        win_counts[refpos] = counts
    extra[name + "_window"] = win_counts

    # --- per-read extra-mismatch detail at the variant site ---
    details = []
    for pcol in bam.pileup("chr3", POS0, POS0 + 1, stepper="nofilter",
                           min_base_quality=0, max_depth=10000):
        if pcol.reference_pos != POS0:
            continue
        for pr in pcol.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            base = aln.query_sequence[pr.query_position] if not pr.is_del else "-"
            is_alt = (base == "A")
            extra_mm = []  # (refpos1based, query_base, ref_base)
            for qpos, rpos0, refb in aln.get_aligned_pairs(with_seq=True):
                if qpos is None or rpos0 is None:
                    continue  # indel gap
                refb_up = refb.upper()
                qb = aln.query_sequence[qpos]
                if qb != refb_up:
                    extra_mm.append((rpos0 + 1, qb, refb_up))
            # exclude the variant itself (C>A at the variant position)
            extra_excl = [m for m in extra_mm if not (m[0] == POS and m[1] == "A" and m[2] == "C")]
            details.append({
                "read": aln.query_name,
                "base": base,
                "is_alt": is_alt,
                "is_duplicate": aln.is_duplicate,
                "mapq": aln.mapping_quality,
                "mismatches_total": len(extra_mm),
                "extra_mismatch_excluding_variant": len(extra_excl),
                "extra_mm_positions": [{"pos": m[0], "q": m[1], "r": m[2]} for m in extra_excl],
            })
    extra[name + "_reads"] = details
    bam.close()

# reference base at this position from the pileup window (tumor majority)
maj = max((v["C"], "C", v["total"]) for v in extra["tumor_window"].values())
extra["ref_base_guess"] = {"maj_count": maj[0], "maj_base": maj[1], "depth": maj[2]}

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0026/evidence_extra.json"
with open(out, "w") as f:
    json.dump(extra, f, indent=2)

# compact printout
for name in ("tumor", "normal"):
    print(f"== {name} reads at variant site ==")
    tally = {}
    for d in extra[name + "_reads"]:
        key = (d["base"], d["extra_mismatch_excluding_variant"])
        tally[key] = tally.get(key, 0) + 1
    for k in sorted(tally):
        print("  base=%s extra_mm(excl variant)=%d : %d reads" % (k[0], k[1], tally[k]))
    print(f"== {name} window non-majority counts (pos 135059{384}-{400} approx) ==")
    for p in sorted(extra[name + "_window"]):
        c = extra[name + "_window"][p]
        if 135059377 <= p <= 135059407:
            nonmaj = c["total"] - max(c["A"], c["C"], c["G"], c["T"])
            print(f"  pos={p} total={c['total']} counts={c} nonmaj={nonmaj}")
# per-tumor-alt-read: distribution of extra mismatches excluding the C>A itself
ta = [d["extra_mismatch_excluding_variant"] for d in extra["tumor_reads"] if d["is_alt"]]
tr = [d["extra_mismatch_excluding_variant"] for d in extra["tumor_reads"] if d["base"] == "C"]
na = [d["extra_mismatch_excluding_variant"] for d in extra["normal_reads"] if d["base"] != "C" and not d["is_del"]]
print("tumor: alt n=%d extra_mm dist=%s ; ref n=%d dist=%s" % (len(ta) and sorted(ta) or [], sorted(ta), len(tr), sorted(tr)[:20]))
print("normal: nonref reads n=%d dist=%s" % (len(na), sorted(na)))
print("saved:", out)