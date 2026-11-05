"""Merge derived features into evidence.json (extractor output preserved)."""
import json, os

D = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(D, "evidence.json")) as f:
    ev = json.load(f)

ev["derived_custom_passes"] = {
    "note": ("Added from my modified extractor copies (VAR0063_bam_access.py + VAR0063_deep.py, "
             "VAR0063_fragments.py, VAR0063_edge.py, VAR0063_scan.py): per-read alignment anatomy, "
             "mate/fragment reconstruction, alignment-edge statistics, and a +/-150bp neighbor scan. "
             "No truth labels, filters, VAF columns, or annotations were consulted."),
    "tumor": {
        "alt_reads_all_start_at_variant": True,
        "alt_leftmost_coord_1bp_all4": "chr11:1873867 (0-based 1873866) for every one of 4 alt reads",
        "alt_cycle_index": "1 of 53, 1 of 57, 1 of 62, 1 of 58 (alt always the first/edge cycle; "
                           "3 of 4 reads are reverse, whose last cycle maps to this edge)",
        "alt_read_lengths": [53, 57, 62, 58],
        "typical_library_read_lengths_window": [53, 66, 76, 84, 90, 114, 117],
        "internal_reads_covering_variant": 21,
        "internal_reads_calling_alt": 0,
        "internal_reads_calling_ref": 21,
        "alt_reads_without_softclipping": 4,
        "mates_cover_variant": False,
        "mate_cigars": ["11S40M", "90M", "19M36S", "23M3D37M"],
        "alt_first10_identical": "GGAGGAGGGA in all 4 (quals differ), NM=1-2, no other Q>=25 mismatch",
        "duplicate_flag_reads": 0,
    },
    "normal": {
        "alt_reads": 2,
        "alt_baseq": [22, 7],
        "alt_readend_dist": [1, 1],
        "alt_shared_extra_mismatch": "both alt reads also call C>T at chr11:1873829 (Q42) and share "
                                     "the A>G at 1873867 at near-read-end positions (low MQ 21-22)",
        "internal_reads_calling_alt": 0,
    },
    "region_scan_150bp": {
        "tumor_sites_with_edge_only_support": ["var+0 (this locus, 4 G edge calls, 0 mid)"],
        "tumor_sites_with_mid_internal_support": [
            "var+102: 12 mid-read A/Q32-42 vs cons G (real-appearing)",
            "var+147: 10 mid C calls vs cons G",
            "var+170: 5 mid G calls",
        ],
        "normal_sites_with_mid_internal_support": [
            "var-38: 17 mid T calls vs cons C",
            "var+72: 5 mid C calls", "var+102: 3 mid A calls", "var+147: 8 mid C calls",
        ],
        "interpretation": ("This locus is the only site whose alt support is exclusively alignment-edge; "
                           "real allele-bearing molecules in this dataset appear as mid-read support."),
    },
    "repeat_context": ("consensus flanks encode a tandem G-rich motif: ...GCTGGC|A|GAGGAG|GGAGGCTGGCAGAG|GCTGGCAGAG... "
                       "(the ~13-14bp motif AGG AGG/A GAGG G repeats around the locus) - G-rich slipped-"
                       "alignment / edge-cycle artifact-prone context"),
}
with open(os.path.join(D, "evidence.json"), "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived_custom_passes")