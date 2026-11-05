"""Merge derived features into evidence.json (VAR0273)."""
import json

P = "evidence.json"
with open(P) as fh:
    ev = json.load(fh)

ev["derived_features"] = {
    "method_note": (
        "Derived from a working copy of the extractor plus custom pileup/MD introspection "
        "of the tumor and normal BAMs (custom_context.py, followup.py, md_check.py, "
        "introspect.py, neighborhood_check.py, start_check.py). No label/filter/annotation "
        "files were read."),
    "fragments": {
        "alt_distinct_query_names": 11,
        "alt_distinct_fragments_qname_tlen_mate": 11,
        "note": "no mate-overlap double counting; 11 alt reads = 11 independent fragments"
    },
    "nm_context_resolution": {
        "tumor_ref_read_NM": {"n": 99, "mean": 1.03, "median": 1, "max": 4},
        "tumor_alt_read_NM": {"n": 11, "mean": 1.73, "median": 2, "max": 3},
        "shared_sample_vs_reference_mismatches": [
            {"pos_1based": 23237610, "reads_show_G": {"tumor": "97/97", "normal": "52/52"}, "both_strands": True},
            {"pos_1based": 23237668, "reads_show_C": {"tumor": "100/100", "normal": "66/66"}, "both_strands": True}
        ],
        "note": ("These two positions carry a uniform non-reference base in ~100% of reads of BOTH "
                 "samples on both strands (MD letters confirm every spanning read mismatches there: "
                 "23/23 and 73/73 at the two positions). They are sample-vs-reference context, not "
                 "candidate-specific, and fully explain alt NM median 2 vs ref median 1."),
        "background_mismatches_excluding_shared_positions": {
            "alt_reads": {"n": 11, "mean": 0.18, "median": 0, "max": 1},
            "ref_reads": {"n": 102, "mean": 0.13, "median": 0, "max": 4},
            "note": "alt reads are no noisier than ref reads once shared positions are excluded"
        },
        "private_alt_read_mismatches": "2 singletons only (rp 23237733 'A' x1, rp 23237745 'C' x1)"
    },
    "start_position_distribution": {
        "alt_reads_start_within_50bp_of_candidate": "8/11",
        "ref_reads_start_within_50bp_of_candidate": "46/99 (0.465)",
        "alt_enrichment_one_sided_binomial_p_approx": 0.07,
        "alt_start_abs_distances_bp": [0, 8, 12, 17, 24, 28, 33, 50, 51, 129, 145],
        "note": "mild, non-significant enrichment; not artifact-like clustering"
    },
    "strand_and_ends": {
        "alt_strand": "9 forward / 2 reverse; Fisher two-sided p=0.116 (not significant vs ref 55F/44R)",
        "alt_within_5bp_of_end": "3/11 (end-dist values 5, 5, 0; other 8 reads 8-41bp)",
        "weakest_read": "one 60bp read starting exactly at the candidate (end-dist 0, BQ 32, private mismatch at +42bp)"
    },
    "neighborhood_pileup": {
        "window_bp": 50,
        "tumor_nonreference_positions": "none besides the two shared sample-vs-reference positions and the candidate",
        "normal_nonreference_positions": "none in +/-50bp (all reads agree with reference or the shared bases)"
    }
}

with open(P, "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json augmented")