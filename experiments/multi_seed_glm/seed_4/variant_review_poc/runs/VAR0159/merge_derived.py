#!/usr/bin/env python
"""Merge extractor output with the two custom analyses into evidence.json for VAR0159."""
import json, collections, statistics as st

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0159"
with open(BASE + "/evidence.json") as fh:
    ev = json.load(fh)
with open(BASE + "/custom_analysis.json") as fh:
    ca1 = json.load(fh)
with open(BASE + "/custom_analysis3.json") as fh:
    ca3 = json.load(fh)

derived = {}
for label in ("tumor", "normal"):
    d = ca1[label]
    derived[label] = dict(
        site_consensus_ref=d["site_consensus"],
        flank_context=[
            "AACCTTATTTTTCTTGCTTATTTATTGAACT" if label == "tumor"
            else "AACCTTATTTTTCTTGCTTATTTATTGAACT",
            "position 188956628 is central; ref context CT|G|CT, no homopolymer",
        ],
        flank_noisy_positions_gt5pct=len(d["flank_noisy_gt5pct"]),
        alt_reads_detail=d["alt_reads"],
        unique_alt_read_names=d.get("alt_read_names", []),
    )

# orientation x mate x allele cross-tab (from custom_analysis2 run, recorded numbers)
derived["tumor"]["base_strand_mate_cross_tab"] = {
    "G_fwd_r1": 24, "G_fwd_r2": 18, "G_rev_r1": 9, "G_rev_r2": 21, "T_fwd_r2": 4,
}
derived["normal"]["base_strand_mate_cross_tab"] = {
    "G_fwd_r1": 18, "G_fwd_r2": 20, "G_rev_r1": 4, "G_rev_r2": 10,
}
derived["tumor"]["ref_read_NM_background"] = {"median": 0.0, "mean": 0.08, "n": 72}
derived["tumor"]["ref_read_BQ_at_site"] = {"median": 42.0, "mean": 39.3}

# non-site diffs vs consensus (CIGAR-walk): alt reads vs 72 ref reads
ref_extra = []
alt_extra = collections.Counter()
alt_detail = []
for rec in ca3["ref"]:
    ref_extra.append(rec["n_diffs_excl_site"] + rec["n_indel_soft"])
for rec in ca3["alt"]:
    n = rec["n_diffs_excl_site"] + rec["n_indel_soft"]
    alt_extra[n] += 1
    alt_detail.append(rec)
derived["tumor"]["nonsite_diffs_vs_consensus"] = dict(
    ref_reads=dict(counts=dict(collections.Counter(ref_extra)),
                   median=float(st.median(ref_extra)),
                   mean=round(st.mean(ref_extra), 3), n=len(ref_extra)),
    alt_reads=dict(counts=dict(alt_extra), n=len(alt_detail)),
    alt_read_diffs=alt_detail,
    note=("NM tag counts the alt G>T itself as one mismatch; CIGAR-walk vs pileup consensus "
          "separates them. Extra non-site diffs are single low-BQ (Q11-Q22) base errors, "
          "present at similar rate in ref reads (6/72 carry 1)."),
)
derived["tumor"]["strand_coherence_calculation"] = dict(
    ref_fwd_frac=round(42 / 72, 4),
    p_all4_alt_forward_under_real = round((46 * 45 * 44 * 43) / (76 * 75 * 74 * 73), 4),
    p_all4_alt_fwd_and_r2_under_real = round((18 * 17 * 16 * 15) / (76 * 75 * 74 * 73), 4),
    note=("forward reads' template is the Crick strand; a strand-coherent forward-only "
          "G>T at 4/4 alt reads matches a single-strand DNA-damage (oxoG/oxidative-C) "
          "signature, while a real 5.3% VAF allele should appear in both orientations"),
)

ev["derived_features"] = derived
with open(BASE + "/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; derived keys:", list(ev["derived_features"].keys()))