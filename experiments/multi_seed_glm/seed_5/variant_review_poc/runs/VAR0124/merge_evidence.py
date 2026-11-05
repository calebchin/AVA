#!/usr/bin/env python
"""Merge shared-extractor report with my custom deep-dive into evidence.json."""
import json, subprocess, sys, os

D = os.path.dirname(os.path.abspath(__file__))
PY = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/venv/bin/python"
SH = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts/extract_pileup_features.py"
tmp = os.path.join(D, "shared_extract_tmp.json")
subprocess.run([PY, "-I", SH, "--variant_id", "VAR0124", "--chrom", "chr8", "--pos", "73953148",
                "--ref", "T", "--alt", "A", "--out", tmp], check=True,
               capture_output=True, cwd=D)
shared = json.load(open(tmp))
custom = json.load(open(os.path.join(D, "evidence.json")))  # currently holds deep-dive output
report = dict(shared)
report["custom_deep_dive"] = dict(
    extractor_copy="VAR0124_extractor.py (local copy of shared extractor; extended)",
    modifications=(
        "added: (1) full per-read table incl. read name/mate/frac-along-read; "
        "(2) ref-read NM distribution baseline; (3) raw base counts incl. low-BQ alt obs "
        "in normal; (4) +/-10bp local pileup context; (5) companion script mm_audit.py "
        "decodes alt-read MD/NM tags and maps base+BQ at every mismatch position."),
    tumor_ref_nm_dist=custom["tumor"]["ref_nm_dist"],
    normal_ref_nm_dist=custom["normal"]["ref_nm_dist"],
    tumor_full_read_table=custom["tumor"]["full_read_table"],
    normal_full_read_table=custom["normal"]["full_read_table"],
    companion_mismatch_audit=dict(
        alt_read_md_tags={
            "K00139:315:HKKFGBBXX:1:2108:3781:23591": "30C0C5T1C13 -> mismatches at 1-based refs 73953141(C),73953142(C),73953148(T=focal),73953150(C); raw-read C>A/T>A all to A",
            "K00139:315:HKKFGBBXX:1:2120:5039:36565": "6C23C0C5T1C14 -> mismatches at 73953117(C,read-BQ11),73953141(C),73953142(C),73953148(T=focal),73953150(C)",
            "K00139:315:HKKFGBBXX:1:1122:15961:7452": "36T1C14 -> mismatches at 73953148(T=focal),73953150(C)",
            "K00139:315:HKKFGBBXX:5:2122:4887:18862": "35T1C14 -> mismatches at 73953148(T=focal),73953150(C)",
        },
        companion_A_at_73953150_bqs=[22, 42, 42, 22],
        companion_reads_are_same_4_molecules_as_focal=True,
        adjacent_pair_73953141_73953142_carried_by=["...23591 (A bq22/11)", "...36565 (A bq22/42)"],
        base_bq_at_sites={
            "73953148": {"T": 37, "A": 4, "A_bqs": [11, 11, 42, 42]},
            "73953150": {"C": 38, "A": 4, "A_bqs": [22, 22, 42, 42]},
            "73953141": {"C": 41, "A": 2, "A_bqs": [11, 22]},
            "73953142": {"C": 41, "A": 2, "A_bqs": [22, 42]},
            "73953117": {"C": 41, "A": 1, "A_bqs": [11]},
        },
        normal_has_zero_A_at_all_companion_sites=True,
        raw_cycle_position_of_focal_A=[15, 16, 16, 16],
    ),
    derived_features=dict(
        tumor_alt_reads_all_reverse=True, tumor_alt_reads_all_read2=True,
        fragment_layout="mates of the 4 alt read2s start at 73952704/776/788/870 (1-based), do not cover the locus -> single-strand support is structural, not random",
        phasing="focal T>A shares a molecule-set with an adjacent C>A (73953150, 2bp away) in 4/4 reads; two reads also carry adjacent C>A pair 73953141/42",
        mismatch_burden_concentration="all non-focal mismatches in the 42-read tumor window are confined to the 4 alt molecules (NM 4/5/2/2); all 37 ref reads NM<=1",
        distinct_alt_read_names=4, distinct_alt_fragment_starts=3,
    ),
)
out = os.path.join(D, "evidence.json")
with open(out, "w") as fh:
    json.dump(report, fh, indent=2)
os.remove(tmp)
print("wrote", out, "keys:", list(report.keys()))