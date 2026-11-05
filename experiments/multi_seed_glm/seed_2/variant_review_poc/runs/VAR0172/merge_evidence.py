import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0172/"
with open(base + "evidence.json") as f: ev = json.load(f)
with open(base + "custom_probe.json") as f: cp = json.load(f)
ev["custom_probe"] = cp["custom_probe"]
ev["custom_probe_notes"] = {
    "derived_by": "VAR0172_extractor.py copy + custom_probe.py / probe3-5 scripts (my own copies in this workdir)",
    "added_features": [
        "per-alt-read read-wide BQ profile and in-read position (qpos_frac)",
        "ref-read NM baseline vs alt-read NM",
        "alt-read mismatches mapped against local ref-read consensus (reads vs pileup consensus per position)",
        "local A-homopolymer context and A-run elongation view",
        "mate starts and duplicate/secondary/qcfail totals",
    ],
    "key_derived_finding": (
        "All 3 tumor alt reads and the 1 normal alt read show consensus G/T->A mismatches at "
        "54594710 and 54594711 in addition to the candidate A at 54594713; the locus is 1bp upstream "
        "of a 7bp A-homopolymer (54594714-54594720), and every extra mismatch extends the A run "
        "upstream = polymerase run-slippage presenting as gapless A substitutions. "
        "Ref reads at the site have NM median 0 (mean 0.22) vs alt reads NM 3-5."
    ),
}
with open(base + "evidence.json", "w") as f: json.dump(ev, f, indent=2)
print("merged; keys:", list(ev.keys()))
