"""Merge extractor output + custom derived features into evidence.json for VAR0063."""
import json, os

D = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0063"

with open(os.path.join(D, "evidence.json")) as f:
    ev = json.load(f)
with open(os.path.join(D, "custom_probe.json")) as f:
    probe = json.load(f)
with open(os.path.join(D, "context_probe.json")) as f:
    ctx = json.load(f)

custom = {}

for k in ("tumor", "normal"):
    p = probe[k]
    alts = p["alt_reads"]
    refs = p["ref_reads"]
    WLO = 1873857   # 0-based window start used by the context probe
    consensus = "GAGGCTGGCAGAGGAGGGAGG"  # most common tumor window (positions 0-based 1873857..1873877)
    # context mismatches: primary reads whose 21bp window differs from consensus
    ctx_mismatch = []
    for r in ctx[k]:
        win = r["win"]
        if win != consensus:
            n = 0
            for i, (a, b) in enumerate(zip(win, consensus)):
                if a != b:
                    n += 1
            if r["var_base"] == "G":
                n -= 1  # exclude the candidate base itself
            if n > 0:
                ctx_mismatch.append(dict(start_1b=r["start_1b"], rev=r["rev"],
                                         mapq=r["mapq"], extra_mismatches=n,
                                         window=win, qname_last=r["qname_last"]))
    custom[k] = {
        "n_alt_reads": len(alts),
        "n_alt_unique_templates": p["n_unique_templates"],
        "n_alt_unique_reference_starts": len(set(a["ref_start"] for a in alts)),
        "alt_reference_starts_0b": sorted(set(a["ref_start"] for a in alts)),
        "alt_reads_all_first_aligned_base": all(a["qpos"] == 0 for a in alts),
        "alt_read_details": [
            dict(qname=a["qname"], strand=("-" if a["is_rev"] else "+"), read1=a["read1"],
                 bq=a["bq"], mapq=a["mapq"], qpos=a["qpos"], qlen=a["qlen"],
                 ref_start_0b=a["ref_start"], ref_end_0b=a["ref_end"],
                 mate_start_0b=a["mate_start"], nm=a["nm"])
            for a in alts],
        "n_ref_reads": len(refs),
        "n_ref_reads_starting_at_or_after_variant_0b_1873866":
            len([r for r in refs if r["ref_start"] >= 1873866]),
        "ref_reference_start_range_0b": [min(r["ref_start"] for r in refs),
                                         max(r["ref_start"] for r in refs)],
        "n_primary_reads_in_context_window": len(ctx[k]),
        "n_reads_with_ctx_mismatch_excluding_candidate":
            len(ctx_mismatch) - len([m for m in ctx_mismatch
                                     if m["start_1b"] >= 1873867
                                     and m["start_1b"] <= 1873867 + 1
                                     and m["extra_mismatches"] == 0]),
        "ctx_mismatch_examples": ctx_mismatch[:10],
        "context_consensus_21bp_0b_1873857_1873877": consensus,
        "normal_alt_read_tail_check": [
            dict(qname=a["qname"], qpos_of_qlen=f"{a['qpos']}/{a['qlen']}",
                 last_cycle=not a["first_cycle"], bq=a["bq"], mapq=a["mapq"], nm=a["nm"])
            for a in alts] if k == "normal" else None,
    }
    custom[k].pop("normal_alt_read_tail_check", None)

ev["custom_features"] = custom
ev["custom_notes"] = [
    "Probe scripts: custom_probe.py (template/pair/cycle detail), context_probe.py "
    "(CIGAR-aware sequence window 0-based 1873857-1873877 with per-read context mismatches).",
    "Tumor: 4 alt reads = 4 distinct templates (4 unique query names), proper pairs, "
    "not duplicates/secondary; ALL 4 have the candidate as their first aligned base "
    "(qpos=0) and share the single reference_start 1873866 (0-based); no soft-clipping.",
    "Tumor: 0 of 21 ref reads start at/after 0-based 1873866; all internal-coverage reads "
    "show A at BQ 32-42, so alt evidence is confined to reads whose alignment boundary "
    "coincides exactly with the variant.",
    "Tumor alt-read downstream sequence matches the ref-consensus exactly except at the "
    "candidate base (NM=1 for 3 of 4 alt reads) -> not a shifted repeat-motif alignment.",
    "Context is G-rich/low-complexity ('GAGGCTGGCAGAGGAGGGAGG' with repeated GGAGG/GGG "
    "motifs); recurrent spurious G's nearby in both samples (tumor: 4 primary ref reads "
    "carry extra mismatches in the 21bp window; normal: G-errors at 0-based 1873866, "
    "1873864, 1865 in read tails).",
    "Normal: 2 alt reads are read tails (query positions 54/56 and 51/53), BQ 7 and 22, "
    "mapq 21/22, NM 2-3, each with additional mismatches within 6 bp of the candidate.",
]

with open(os.path.join(D, "evidence.json"), "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated")