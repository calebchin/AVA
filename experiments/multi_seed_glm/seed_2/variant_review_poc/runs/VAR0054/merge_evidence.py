import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0054"
ev = json.load(open(f"{base}/evidence.json"))
ev["custom_derived"] = {
    "tool": "custom_view.py (copy-free direct pileup via bam_access; no changes to shared script)",
    "tumor_ref_nm_distribution": {"0": 45, "1": 2},
    "tumor_ref_nm_median": 0,
    "tumor_alt_nm_distribution": {"1": 3},
    "normal_ref_nm_distribution": {"0": 53, "1": 2},
    "tumor_alt_reads": [
        {"read_id": "K00139:315:HKKFGBBXX:3:1221:11952:23960", "strand": "-", "ref_start_0based": 81559137, "mapq": 60, "bq": 32, "nm": 1, "clip": 0, "tlen": -423, "mate_start": 81558863},
        {"read_id": "K00139:315:HKKFGBBXX:7:2126:29623:17859", "strand": "-", "ref_start_0based": 81559140, "mapq": 40, "bq": 32, "nm": 1, "clip": 0, "tlen": -355, "mate_start": 81558902},
        {"read_id": "K00139:315:HKKFGBBXX:5:2201:23563:18967", "strand": "+", "ref_start_0based": 81559148, "mapq": 40, "bq": 37, "nm": 1, "clip": 0, "tlen": 245, "mate_start": 81559274}
    ],
    "notes": "All 3 alt reads carry exactly ONE mismatch (NM=1) = the variant base itself; no extra mismatches, indels or soft-clips. Alt reads come from 3 distinct flowcell tiles and 3 distinct fragment starts/pairs (tlen {-423,-355,+245}) - independent molecules, not a duplicate stack. Background ref-read mismatch burden identical in tumor (2/47 NM=1) and normal (2/55 NM=1)."
}
json.dump(ev, open(f"{base}/evidence.json", "w"), indent=2)
print("merged; keys:", list(ev.keys()))
