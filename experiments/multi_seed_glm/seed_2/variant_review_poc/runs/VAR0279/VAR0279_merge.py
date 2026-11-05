"""Merge derived features into evidence.json for VAR0279 and write nothing else."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0279"
ev = json.load(open(P + "/evidence.json"))
extra = json.load(open(P + "/extra_features.json"))
frag = json.load(open(P + "/extra_fragment_info.json"))

ev["derived_features"] = {
    "note": "Custom script (VAR0279_extra.py / VAR0279_fragcheck.py, run from workdir against shared read-only bam_access). "
            "No changes to the shared extractor; this block only appends derived views. Alt reads were re-verified using "
            "get_aligned_pairs (the 1S52M read at ref_start ~115906965 is REF, not ALT).",
    "tumor_alt_reads_detail": frag["alt_reads_fragment_info"]["tumor"],
    "normal_alt_reads_detail": frag["alt_reads_fragment_info"]["normal"],
    "site_end_dist_context": frag["site_end_dist_hist"],
    "neighborhood_scan_minus25_to_plus25": {
        "tumor_positions_with_alt_letter_beyond_site": [k for k in extra["tumor"]["neighborhood_alt_like"] if k not in ("-23", "-22", "-14", "-6", "-2", "-1", "2", "6", "8", "10", "12")],
        "max_count_at_any_neighborhood_position": 1,
        "interpretation": "Neighborhood ALT-letter counts of 24-28 per position only reflect the local G-rich context (majority base G at those offsets); the only neighborhood offsets where the ALT letter is the MINORITY base carry exactly 1 read each (tumor offset -10, +14). No local cluster of the ALT base."
    },
    "tumor_alt_read_cigars": ["94M", "91M", "67M", "66M"],
    "tumor_alt_read_nm_list": [2, 2, 1, 1],
    "tumor_alt_read_end_distance_note": "Alt reads sit 1, 13, 13, 14 bp from a read end (vs site-wide median left-end distance 51 bp; frac_left<=14 = 0.16 of all tumor reads). 3/4 alt reads within 14 bp of an end, 1/4 within 1 bp.",
    "tumor_alt_pairs": "3/4 proper pairs; 1 alt read (MQ35) improperly paired with mate far away (tlen 0).",
    "normal_sole_alt_read": "BQ 11 (vs normal ref median BQ 42) -> sequencing error, not germline support."
}
ev["derived_features"]["neighborhood_scan_minus25_to_plus25"]["tumor_positions_with_alt_letter_beyond_site"] = ["-10", "14"]

json.dump(ev, open(P + "/evidence.json", "w"), indent=2)
print("merged ok; top keys:", list(ev.keys()))