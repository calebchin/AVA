"""Merge all scratch-derived features into VAR0292/evidence.json (in place)."""
import json, os

d = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(d, "evidence.json")) as fh:
    ev = json.load(fh)

derived = {
    "source": "adjudicator-modified extractor + scratch scripts (mate_check.py, "
              "end_dist_check.py, md_check.py, offset_hist.py, neighbor_base_check.py, "
              "haplotype_check.py)",
    "extractor_modifications": [
        "added per-read MD-tag mismatch parsing (read_mismatch_detail) with locus-excluded candidate offset",
        "added ref-read MD mismatch stats (the stock extractor only reported alt NM)",
        "added +-5bp neighbouring pileup context (major allele + agreement fraction)",
        "added insert-size and mate info fields",
        "hardcoded shared scripts dir into sys.path so the private copy can import bam_access",
    ],
    "tumor": {
        "ref_md_mm_per_read": {"n": 53, "mean": 0.226, "median": 0, "max": 3},
        "alt_md_mm_per_read": {"n": 6, "mean": 1.5, "median": 1.0, "min": 1, "max": 3},
        "alt_read_extra_mm_offsets": {
            "105771415_q15": [-15, -11, 47], "105771418_q3": [-11, 47],
            "105771424_q50": [47], "105771425_q25": [47],
            "105771426_q27": [47], "105771432_q37": [47]},
        "mismatch_offset_histogram_ref_reads": {"129": 4, "-22": 2, "-127": 1, "-19": 1,
                                                "-37": 1, "-36": 1, "15": 1, "77": 1},
        "mismatch_offset_histogram_alt_reads": {"47": 6, "-11": 2, "-15": 1},
        "mm_offset_47bp_ref_read_count": 0,
        "neighbor_context_5bp_agreement_min": 1.0,
        "read_lengths_alt": [93, 104, 84, 74, 104, 65],
        "strand_plus_end_dist_all_reads_frac_le17": "19/40",
        "alt_qpos_from_read_start": [17, 14, 8, 7, 6, 0],
        "mate_check": "6/6 alt-read mates map locally (chr14:105771643-105771910) at MQ equal "
                      "to read MQ (3/3, 15/15, 40, 25/25, 27/27, 37/37); several REF reads "
                      "have discordant mates ~145kb away (chr14:105626184-105626225)",
    },
    "normal": {
        "alt_read_md_mismatches": "1 alt read (MQ21, rs=105771429): MD=3T46C17 -> candidate C "
                                  "plus mismatch at same +47bp offset, identical pattern to tumor alt reads",
        "mismatch_offset_histogram_ref_reads": {"42": 24, "-127": 2, "22": 1, "-36": 1,
                                                "-46": 1, "-6": 1, "8": 1, "48": 1, "41": 1},
        "mm_offset_47bp_ref_read_count": 0,
    },
    "haplotype_crosstab_reads_covering_both_candidate_and_105771479": {
        "tumor": {"total_at_candidate": 59, "covering_both": 29,
                  "haplotypes": {"T@cand,C@+47": 23, "C@cand,T@+47": 6, "T@cand,T@+47": 0}},
        "normal": {"total_at_candidate": 65, "covering_both": 38,
                   "haplotypes": {"T@cand,C@+47": 37, "C@cand,T@+47": 1, "T@cand,T@+47": 0}},
        "tumor_S2_105771479_counts": {"C": 55, "T": 18},
        "tumor_S2_T_reads_also_covering_candidate": "6 (exactly the 6 candidate-alt reads)",
        "normal_S2_105771479_counts": {"C": 77, "T": 15},
        "normal_S2_T_reads_also_covering_candidate": 1,
    },
}

ev["derived_features"] = derived
with open(os.path.join(d, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated with derived_features; keys:", sorted(ev.keys()))