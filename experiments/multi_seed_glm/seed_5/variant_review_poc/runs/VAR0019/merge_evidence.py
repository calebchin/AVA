"""Merge extractor evidence.json with VAR0019-derived features."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "evidence.json")) as f:
    ev = json.load(f)

ev["derived_features_VAR0019"] = {
    "method": "custom scripts deep_view.py / mismatch_profile.py / wide_view.py (agent-written, in this dir); "
              "reads fetched via bam_access over +/-150bp; consensus = MQ>=55 & NM==0 ref reads; "
              "shared-haplotype groups = reads with >=1 consensus mismatch at same ref positions.",
    "alt_mapq_breakdown": "7 alt reads: MQ0 x3 (reads ...46832, ...30500, ...21991), MQ27 x1 (...30939), MQ33 x3 (...35897, ...41997, ...3285); ref reads: median MQ 60, min 21, MQ0 count 0/38.",
    "alt_read_left_edge_distances": [3, 8, 9, 11, 18, 43, 48],
    "alt_reads_within_11bp_of_alignment_left_edge": "4/7",
    "shared_secondary_mismatch_haplotype": {
        "alt_reads_carrying_23941263A_in_addition_to_23941275T": ["...35897 (MQ33)", "...30939 (MQ27)", "...41997 (MQ33)"],
        "reads_with_T_only": 4,
        "tumor_reads_carrying_A_at_23941263": 3,
        "normal_reads_carrying_A_at_23941263": 0,
        "note": "3/7 alt reads share an exclusive second mismatch at 23941263A at BQ42 (one BQ11); no other read in window carries it.",
    },
    "local_mis_mapping_pocket": {
        "tumor_MQ0_reads_within_150bp": 42,
        "normal_MQ0_reads_within_150bp": 19,
        "other_shared_lowMQ_mismatch_haplotypes_tumor": {
            "23941225C": 7,
            "23941164T_23941171T_23941173T": 4,
        },
        "note": "locus sits in a low-mappability pocket with at least two other divergent-haplotype low-MQ read clusters nearby in the tumor; normal has a comparable MQ0 halo.",
    },
    "strand": "alt 1 fwd / 6 rev vs ref 15 fwd / 23 rev (Fisher p=0.39)",
    "normal_alt_allele_absence": "0/32 normal reads carry T at 23941275; binomial P(0 alt | true VAF 0.156) ~ 0.005",
    "error_background_in_normal": "normal pileup shows scattered single T calls at 23941262/23941266/23941268/23941274 from low-MQ multi-mismatch reads (e.g. NM=7 read at MQ40), i.e. the local read set does produce edge/mapping T-errors.",
}

with open(os.path.join(HERE, "evidence.json"), "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json merged, keys:", list(ev.keys()))