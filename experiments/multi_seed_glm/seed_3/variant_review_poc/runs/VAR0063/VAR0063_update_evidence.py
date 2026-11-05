import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0063/evidence.json"
with open(EV) as f:
    ev = json.load(f)

ev["derived_features"] = {
    "probe": "VAR0063_probe3/5/6/7.py: per-read dump, 15bp-prefix vs derived ref consensus, end-distance audit",
    "ref_context_derived_from_NM0_MQ30plus_reads_1873852_1873882":
        "AGGAGGGAGGCTGG|C|AGAGGAGGGAGGCTGG (pipe = locus 1873867 = A, 15x NM=0 support)",
    "tumor_alt_reads_first15_aligned_bases": [
        "GGAGGAGGGAGGCTG mq15 nm1", "GGAGGAGGGAGGCGG mq30 nm2",
        "GGAGGAGGGAGGCTG mq42 nm1", "GGAGGAGGGAGGCTG mq48 nm1"],
    "tumor_alt_prefix_vs_ref_mismatches_excluding_locus": [0, 1, 0, 0],
    "tumor_alt_reads_all_begin_at_locus": True,
    "tumor_alt_alignment_start_all": 1873866,
    "tumor_alt_mate_starts": [1874286, 1873457, 1873642, 1873604],
    "tumor_alt_strand_note": "3/4 alt reads are reverse; for reverse reads the first aligned ref base is the LAST physical cycle -> variant base at physical read end in 4/4 alt reads",
    "tumor_ref_read_index_of_locus": [116, 101, 73, 57, 50, 50, 47, 38, 38, 38, 37, 37, 26, 25, 24, 21, 19, 16, 9, 8, 2],
    "tumor_ref_reads_within_5bp_of_end": 1,
    "tumor_alt_reads_within_5bp_of_end": 4,
    "normal_alt_reads_note": "both forward reads, locus at 2nd-to-last physical cycle, BQ 22/7, NM 3/2 -> random terminal-cycle error signature",
    "no_hard_clip_no_softclip_in_alt_reads": True,
    "reads_starting_at_locus": 4,
    "reads_starting_at_locus_all_carry_G": True,
    "neighboring_start_positions_present": [1873864, 1873868, 1873869, 1873869, 1873871, 1873875, 1873880, 1873880]
}

with open(EV, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived_features")