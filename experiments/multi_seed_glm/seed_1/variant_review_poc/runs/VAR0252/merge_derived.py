#!/usr/bin/env python
"""Merge derived (probe2-4) features into evidence.json as 'derived_features'."""
import json, sys

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0252/evidence.json"
SRC = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0252"

derived = {
    "method_note": ("custom probes (probe.py/probe2.py/probe3.py/probe4.py inside the VAR0252 run dir) added: "
                    "ref-read NM baseline from NM-tag collection, local consensus from NM==0 tumor reads, "
                    "per-position mismatch map of alt reads vs that consensus, neighbor-position pileups, "
                    "AS/XS alignment-score tags, mate positions; the shared extract_pileup_features.py was "
                    "copied unmodified to VAR0252_extractor.py and run unchanged."),
    "tumor_ref_nm_baseline": {
        "nm_median": 0.0,
        "nm_list_sorted": [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,3],
        "note": "26/29 ref reads NM=0; alt reads (below) all NM 4-6"
    },
    "tumor_consensus_local_NM0_reads": {
        "window": "67282020-67282099",
        "sequence": "GTTCCCCCCTTTCCCTTTCCCTTTCCCTTTTCCTTCCCTTTTTCCTTTCCTTTCCTTTCCTTTTTCCTCTCCTTTCTTCT",
        "base_at_67282064": "C",
        "consensus_cov_min_median_max": [16, 22, 27]
    },
    "tumor_alt_read_mismatches_vs_local_consensus": {
        "K00139:315:HKKFGBBXX:3:2224:26740:23696": ["67282064C>T", "67282065C>T", "67282069C>T", "67282070C>T", "67282074C>T"],
        "K00139:315:HKKFGBBXX:5:1207:14601:44335": ["67282064C>T", "67282065C>T", "67282070C>T", "67282075C>T", "67282080C>G"],
        "K00139:315:HKKFGBBXX:7:2106:29003:7856": ["67282064C>T", "67282065C>T", "67282070C>T", "67282104C>T"],
        "K00139:315:HKKFGBBXX:1:1220:27481:19213": ["67282064C>T", "67282065C>T", "67282069C>T", "67282070C>T", "67282075C>T", "67282104C>T"],
        "shared_core_block": ["67282064C>T", "67282065C>T", "67282070C>T"],
        "variable_extras": ["67282069C>T", "67282074C>T", "67282075C>T", "67282080C>G", "67282104C>T"],
        "note": ("every alt read carries, in cis, a block of additional C>T conversions around the candidate "
                 "(immediately adjacent 67282065 and 67282070 shared by all 4) -> alternate haplotype/damage pattern, "
                 "not an isolated single-base variant")
    },
    "neighbor_position_pileups_tumor": {
        "67282065": {"C": 28, "T": 4, "altT_bq": [27, 27, 11, 27], "alt_strand": "all forward, same 4 reads"},
        "67282069": {"C": 32, "T": 2, "altT_bq": [27, 11]},
        "67282070": {"C": 28, "T": 4, "altT_bq": [11, 22, 11, 11], "alt_strand": "all forward, same 4 reads"},
        "67282074": {"C": 31, "T": 1, "altT_bq": [11]},
        "67282075": {"C": 30, "T": 2, "altT_bq": [11, 11]},
        "67282080": {"C": 30, "G": 1, "altG_bq": [11]},
        "67282104": {"C": 30, "T": 3, "altT_bq": [11, 11, 22]},
        "note": ("the shared adjacent conversions 67282065/67282070 are the SAME 4 forward-strand reads and carry "
                 "LOW base qualities (11-27) while the candidate base itself is BQ 32-42")
    },
    "neighbor_position_pileups_normal": {
        "67282065": {"C": 61}, "67282070": {"C": 61}, "67282104": {"C": 61},
        "note": "61/61 C at every neighbor position in the normal"
    },
    "tumor_alignment_scores": {
        "alt_reads": [
            {"name": "3:2224:26740:23696", "cigar": "63M", "len": 63, "NM": 5, "AS": 41, "XS": 31, "mapq": 60, "mate_rstart": 67282285, "ins": 390},
            {"name": "5:1207:14601:44335", "cigar": "55M", "len": 55, "NM": 5, "AS": 30, "XS": 26, "mapq": 40, "mate_rstart": 67282420, "ins": 528},
            {"name": "7:2106:29003:7856",  "cigar": "54M", "len": 54, "NM": 4, "AS": 35, "XS": 28, "mapq": 55, "mate_rstart": 67282492, "ins": 515},
            {"name": "1:1220:27481:19213", "cigar": "53M", "len": 53, "NM": 6, "AS": 28, "XS": 29, "mapq": 40, "mate_rstart": 67282468, "ins": 516}
        ],
        "ref_reads_example_10": {"AS": "full-length match", "XS": [29,29,29,29,29,28,26,29,29,33], "mapq": all(60 for _ in range(10)) and 60},
        "note": ("ref reads: AS == read length, XS 26-33 (no ambiguity); alt reads: AS 28-41 well below read length "
                 "and XS 26-31 nearly tied with AS (read 4: XS 29 > AS 28) -> near-tied alternative placement, "
                 "mapping ambiguity limited to exactly the alt-supporting reads"),
        "alt_read_lengths": [63, 55, 54, 53],
        "ref_read_length_unique_sorted": [53, 55, 56, 57, 58, 61, 62, 66, 74, 80, 81, 84, 93, 101, 110, 113, 120, 130, 132, 144, 149, 150]
    }
}
ev = json.load(open(EV))
ev["derived_features"] = derived
json.dump(ev, open(EV, "w"), indent=2)
print("merged; keys now:", list(ev.keys()))