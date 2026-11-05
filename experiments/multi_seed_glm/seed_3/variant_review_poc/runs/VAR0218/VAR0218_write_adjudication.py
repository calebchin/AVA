import json

reasoning_trace = """STEP 1 - Run shared extractor. Tumor: depth 50, ref 45, alt G 5, VAF 0.10. Normal: depth 44, alt 0 (0/44). No other bases, no indel spanning the locus.

STEP 2 - Strand balance. Tumor alt reads: 5 forward / 0 reverse (fisher p=0.054). Critically, opposite-strand coverage is NOT starved: tumor ref reads are 22 fwd / 23 rev. So at a balanced-coverage locus a real 10% variant should be seen on both strands with probability ~94%; seeing 5/0 has ~6% chance. First strike against real.

STEP 3 - Read-level view (VAR0218_custom_view.py). All alt reads are forward strand, 53bp. Distance to nearest read end: 3, 17, 19, 27, 27 (one read 3bp from its 3' end). Note: the extractor's 'all within 30bp of end' is uninformative here because a 53bp read can be at most 26bp from its nearest end; the true picture is middling, not strongly end-clustered. Alt base qualities 22-37 vs ref median 42 - the alt bases are systematically ~10-20 phred below typical ref bases. Two alt reads sit at same start 17845729 (one dup-marked, one unmarked NM=7/mapq40).

STEP 4 - Mismatch burden (VAR0218_nm_check.py). Ref reads at this locus: NM median 0, max 3 (46 reads). Alt reads: NM median 3.5, mean 4.17, max 7 (6 alt reads) - every single alt read carries at least one additional mismatch. This asymmetry (46 ref reads mostly perfect vs 6 alt reads all noisy) is the classic signature of an errored/damaged molecule population, not a clean point variant.

STEP 5 - Where are the extra errors (VAR0218_mismatch_map.py). The alt reads' additional mismatches form a recurring low-BQ (7-11) error cluster in the 17845749-17845778 window: G>T at 17845750 on 3 independent molecules (BQ 11), G>T at 17845760 on 3 molecules (BQ 7), C>T/C->T-type at 17845770 on 3 molecules, plus A>T at 17845766/76/78. One alt read carries a 2bp deletion (67M2D6M), another has mapq 40, a nearby ref read also shows 52M2D - a small indel/region with local errors. The candidate A>G sits inside a local error-prone window on reads that are otherwise riddled with low-quality G>T errors - consistent with a systematic/context error (or damage) event, and all on one strand.

STEP 6 - Normal. 0/44 reads carry the alt; if germline we would expect ~22 alt reads in normal (or heterozygous signal). Completely absent - so if real, it is somatic, but the tumor evidence itself is artifact-shaped.

STEP 7 - Integrate. For real: 4 distinct fragment starts (one dup), no MQ0/decent MQ (4/5 at 60), no soft-clipping, alt BQ all >=22, normal clean. Against real: 100% strand-limited support despite balanced opposite-strand coverage (~6% chance event), uniform NM excess on every alt read (median 3.5 vs ref 0), systematically depressed alt BQ (22/22/25... vs ref median 42), a recurring G>T error cluster at BQ 7-11 on the same molecules, one dup and two alt reads sharing a fragment start, one read only 3bp from read end. At 5 alt reads, absence of some artifact signatures is weak positive evidence; the noisy-molecule + strand-limited pattern dominates.

CONCLUSION - artifact. p_real = 0.15, confidence medium (5 read count limits certainty; a true low-VAF damaged-read-flanked variant cannot be fully excluded)."""

verdict_object = {
    "variant_id": "VAR0218",
    "verdict": "artifact",
    "p_real": 0.15,
    "confidence": "medium",
    "decisive_features": [
        "5/5 tumor alt reads forward strand while ref reads are balanced 22 fwd/23 rev (fisher p=0.054)",
        "alt reads NM median 3.5 / mean 4.17 / max 7 vs ref reads NM median 0 / max 3 (n=46)",
        "recurring G>T errors at 17845750, 17845760 and 17845770 at BQ 7-11 on 3 independent alt molecules",
        "alt base qualities 22-37 vs ref median 42; two alt reads at BQ 22, one at mapq 40",
        "alt absent in normal 0/44 but only 4 distinct fragment starts with 1 duplicate in tumor"
    ],
    "justification": "Tumor shows 5 G-supporting reads (vaf 0.10) that are all forward-strand while ref reads are balanced 22/23 by strand - a >94%-expected two-strand event showing 5/0. Every alt read has elevated NM (median 3.5, max 7) versus ref reads' median 0, and their extra mismatches form a recurring, low-quality G>T/C>T error cluster at BQ 7-11 across the 17845749-17845778 window, with one alt read carrying a 2bp deletion and another at mapq 40. Alt bases are BQ 22-37 vs ref median 42, two alt reads share a fragment start, one is duplicate-marked, and one sits 3bp from the read end. Normal is clean (0/44), so not germline, but the tumor support is a noisy single-strand molecule population, not clean variant evidence.",
    "key_features": {
        "tumor_depth": 50, "tumor_alt": 5, "tumor_vaf": 0.10,
        "normal_depth": 44, "normal_alt": 0,
        "alt_strand_fwd": 5, "alt_strand_rev": 0,
        "ref_strand_fwd": 22, "ref_strand_rev": 23,
        "strand_bias_fisher_p": 0.05398,
        "alt_bq_median": 32, "alt_bq_min": 22, "ref_bq_median": 42,
        "alt_mapq_median": 60, "alt_mapq_min": 40, "alt_mapq0": 0,
        "alt_nm_median": 3.5, "alt_nm_mean": 4.17, "alt_nm_max": 7,
        "ref_nm_median": 0, "ref_nm_mean": 0.98, "ref_nm_max": 3,
        "alt_frac_distinct_starts": 0.8, "alt_duplicate_reads": 1,
        "alt_softclipped_reads": 0, "alt_min_dist_to_read_end": 3,
        "alt_reads_with_extra_lowBQ_errors": 6,
        "G_T_errors_at_17845750": 3, "G_T_errors_at_17845760": 3, "errors_at_17845770": 3
    }
}

with open("adjudication.json", "w") as f:
    json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object}, f, indent=2)
print("adjudication.json written")
