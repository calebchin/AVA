#!/usr/bin/env python
"""Merge custom derived features into evidence.json (VAR0111)."""
import json

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0111/evidence.json"
with open(path) as fh:
    ev = json.load(fh)

ev["derived_features"] = {
    "source": "custom scripts custom_view.py / mate_check.py / neighborhood_scan.py run in VAR0111 dir (copies/derivatives of shared extractor, not modifying shared scripts)",
    "tumor": {
        "alt_distinct_qnames_molecules": 5,
        "alt_reads_minus_strand": 4,
        "alt_reads_plus_strand": 1,
        "minus_strand_frac_of_alt_reads": 0.8,
        "ref_reads_minus_strand_frac": 0.677,
        "discordant_mate_fragment": {
            "qname": "K00139:315:HKKFGBBXX:3:1208:20782:19248",
            "fragment_tlen": 106,
            "read_fwd": {"base": "A", "bq": 42, "nm": 1, "mapq": 40, "softclip": 6, "ref_start": 28190233},
            "read_rev_mate": {"base": "G", "bq": 42, "nm": 0, "mapq": 60, "ref_start": 28190232},
            "note": "overlapping mates of one 106bp fragment disagree: one clean ref G (NM=0), one alt A"},
        "clean_alt_fragment_support": 4,
        "alt_qpos_in_read": [18, 18, 16, 16, 15],
        "alt_bq_values": [22, 37, 42, 22, 32],
        "alt_mapq_values": [60, 60, 40, 60, 44],
        "plus_strand_alt_reads_mapq_softclip": "both-sample plus-strand A reads share signature mapq=40, softclip 5-6bp, ref_start 28190231-33",
        "site_is_CpG": True,
        "local_context_5bp": "CAGCG[+G/A]TGAGC",
        "background_minor_alleles_pm30bp": {"28190222_T>A": 2, "28190225_G>C": 1, "28190228_T>C": 1, "28190265_T>G": 1, "28190275_A>C": 1}
    },
    "normal": {
        "alt_distinct_qnames_molecules": 2,
        "alt_read_1": {"strand": "+", "bq": 42, "mapq": 40, "nm": 1, "softclip": 5, "ref_start": 28190231, "mate_spans_site": False},
        "alt_read_2": {"strand": "-", "bq": 11, "mapq": 60, "nm": 2, "softclip": 0, "ref_start": 28190231},
        "low_qual_normal_alt_reads": 1,
        "background_minor_alleles_pm30bp": {"28190232_A>C": 1, "28190242_T>C": 1, "28190266_G>T": 1, "28190267_G>T": 1}
    },
    "comparison": {
        "tumor_vaf_reads": 0.0714,
        "normal_vaf_reads": 0.0286,
        "tumor_clean_fragments_vs_site_background": "4 clean alt fragments in tumor vs 2 A-molecules in normal (the same allele recurs in the normal)",
        "typical_neighbor_position_minor_load": "0-2 reads/site at depth 45-81 (mostly singletons)",
        "variant_site_minor_load_tumor_vs_normal": "5 vs 2"
    }
}

with open(path, "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated:", sorted(ev.keys()))