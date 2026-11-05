import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0038/evidence.json"
d = json.load(open(p))
d["custom_analysis"] = {
    "note": "Derived with local copy VAR0038_extractor.py helper scripts (cigar-walking over full reads, ±400bp window; corrected for 0-based reference offsets).",
    "tumor_alt_nm_hist": {"2": 17, "4": 1},
    "tumor_ref_nm_hist": {"0": 85, "1": 4, "2": 1, "3": 1},
    "normal_ref_nm_hist": {"0": 65, "1": 1, "3": 1},
    "alt reads carry a second reference mismatch at chr8:112935313 (T>G vs consensus, BQ 42/37)": "all 18 alt reads",
    "linked_dinucleotide_haplotype_1based": {
        "reference": {"112935312": "C", "112935313": "T", "112935314": "G"},
        "tumor_alt_reads (18)": {"112935312": "C", "112935313": "G", "112935314": "A"},
        "tumor_other_reads (90)": {"112935312": "C", "112935313": "T", "112935314": "G"},
        "normal_all_reads (67)": {"112935312": "C", "112935313": "T", "112935314": "G"}
    },
    "column_112935313_tumor": {"T": 92, "G": 18},
    "column_112935313_normal": {"T": 68},
    "column_112935314_tumor": {"G": 91, "A": 18},
    "column_112935314_normal": {"G": 67},
    "error_profile": "All tumor ref reads with NM>=1 (6/91) have diffs only at BQ<=11 positions (sequencing noise); single NM=4 alt read has 2 extra diffs at BQ 7/11.",
    "indels_in_window_plusminus15bp": 0,
    "alt_reads_all": "NM exactly equals the 2 linked base changes; no other reference mismatches in +-150bp on any alt read (16/18 have zero extra diffs vs consensus, 1 read has the two BQ7/11 noise cols)"
}
json.dump(d, open(p, "w"), indent=2)
print("merged; keys:", list(d.keys()))
