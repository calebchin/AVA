#!/usr/bin/env python
"""VAR0031: merge custom derived features into evidence.json."""
import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0031/evidence.json"
CX = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0031/context.json"

ev = json.load(open(EV))
cx = json.load(open(CX))

alt = [r for r in cx["tumor_read_detail"] if r["role"] == "ALT"]
ev["derived"] = {
    "r1r2_split": {
        "tumor": {"R1_calls": 18, "R1_nonref": 0, "R2_calls": 20, "R2_nonref": 3},
        "normal": {"R1_calls": 21, "R1_nonref": 0, "R2_calls": 18, "R2_nonref": 2},
        "note": "all 5 non-reference calls across both samples occur on read2; R1/R2 coverage is balanced (18/20, 21/18)"},
    "tumor_alt_read_cycles": [
        {"qname": a["qname"], "rev": a["is_rev"], "mq": a["mq"], "bq": a["bq"],
         "nm": a["nm"], "cigar": a["cigar"],
         "variant_offset_from_read_start": None} for a in alt],
    "flank_background_pct30bp": {
        "tumor_cols_noncons_gt0": cx["tumor_mismatch_background"]["cols_noncons_gt_0"],
        "tumor_mean_noncons_frac": cx["tumor_mismatch_background"]["mean_noncons_frac"],
        "normal_mean_noncons_frac": cx["normal_mismatch_background"]["mean_noncons_frac"],
        "note": ("73231710 (cons T) and 73231747 (cons A) are consensus positions, "
                 "NOT recurrent error sites; window background error ~0.07-0.26%, "
                 "miscalls almost all BQ<=22")},
    "high_bq_miscalls_in_flank_30bp": [
        {"pos": 73231720, "sample": "tumor", "base": "G", "bq": 32, "mq": 40},
        {"pos": 73231720, "sample": "tumor", "base": "G", "bq": 42, "mq": 43},
        {"pos": 73231720, "sample": "tumor", "base": "G", "bq": 32, "mq": 55},
        {"pos": 73231771, "sample": "tumor", "base": "G", "bq": 32, "mq": 55,
         "note": "same NM=3 read as the locus call; second phantom G near the read end (offset 52/56)"},
        {"pos": 73231747, "sample": "normal", "base": "G", "bq": 84, "mq": 52,
         "note": "consensus at 73231747 is A in both samples (36/38 tumor, 48/50 normal); a confident-but-wrong phantom call on a sub-60-MQ read"},
    ],
    "mapq_context": {
        "tumor_mapq_dist_locus": {60: 32, 59: 1, 55: 1, 43: 1, 40: 2, 33: 1},
        "tumor_ref_reads_under60_mapq": 3,
        "normal_mapq_dist_locus": {60: 38, 13: 1},
        "note": ("all 3 tumor alt reads are among the only 6 sub-MQ60 reads at the "
                 "locus; 32/38 ref reads are MQ60. Hypergeometric P(3 alt reads all "
                 "sub-MQ60 by chance | real variant) ~ 0.002. Normal: only sub-MQ60 "
                 "read is the junk G read (MQ13).")},
    "multimapping_context": {
        "tumor_ref_read_xa_tag": "K00139:315:HKKFGBBXX:1:1106:2725:28267 has XA chr15,+74727384,6S48M,1",
        "note": "ref-read alternate placement on chr15 shows a paralogous repeat-family copy exists; all 3 alt reads carry no XA but sit at MQ 40-55 vs 60 for the rest of the pileup",
        "consensus_51bp_context": "TCCTCCCACCTTGGCTTACCAAAGTCCTGGGATTACAGGCGTGAGCCACCG",
        "context_gc_pct": 58.8,
        "alt_reads_no_other_mismatches_within_10bp": 0,
        "indel_ops_within_20bp_of_locus": 0,
        "tumor_reads_with_D_anywhere_near_window": 1,
    },
    "mate_check": {
        "tumor_alt_fragments": 3,
        "mates_overlap_locus": 0,
        "note": "mates of all 3 alt fragments start outside the locus (73231367, 73231721, 73231769) so no mate-base confirmation is possible; all pairs proper, not duplicates"},
    "fisher_tumor_vs_normal_alt": 0.358,
}

json.dump(ev, open(EV, "w"), indent=2)
print("evidence.json updated with derived section")

verdict = {
    "variant_id": "VAR0031",
    "verdict": "artifact",
    "p_real": 0.20,
    "confidence": "medium",
    "decisive_features": [
        "all 3 tumor alt reads have MAPQ 40-55 while 32/38 ref reads are MQ60 (hypergeometric P~0.002)",
        "ref read XA tag chr15:+74727384 shows a paralogous copy; alt reads are the ambiguous placements",
        "normal contains an 84-BQ phantom G at 73231747 on an MQ52 read (consensus A 48/50): high-BQ does not mean real here",
        "NM=3 alt read carries a second phantom G (BQ32) at 73231771, offset 52/56 and its locus G at offset 1: errors at both read ends",
        "all 5 non-ref calls in tumor+normal are R2 (0 of 39 R1 calls); the only normal G read is BQ11/MQ13/11S junk"
    ],
    "justification": (
        "Tumor 3/38 G (VAF 7.9%); normal's G read is junk (BQ11, MQ13, 11S) "
        "- not germline. Paper-clean: BQ>=32 all 3, strands 2F/1R (p=0.56), 3 fragments/2 "
        "lanes, no clips/indels nearby. But all 3 alt reads are the only sub-MQ60 "
        "placements here (MQ 40/43/55 vs 32/38 ref at MQ60; P~0.002 if real) in a GC 58.8% "
        "repeat motif with an XA-tagged chr15 paralog. Precedent phantom: BQ84 G in NORMAL at 73231747 (consensus A 48/50); BQ32 G at "
        "73231771 from the same NM=3 read calling this locus G 1bp from its start. All 5 "
        "non-ref calls in both samples are read2 (0/39 R1). Background error here is "
        "0.1-0.3% at BQ<=22. Parsimonious: misaligned repeat reads with confident bases."
    ),
    "key_features": {
        "tumor_depth": 38, "tumor_alt": 3, "tumor_vaf": 0.079,
        "tumor_alt_bq_median": 32.0, "tumor_alt_bq_min": 32.0, "tumor_alt_bq_max": 42.0,
        "tumor_alt_mapq": [40, 43, 55], "tumor_ref_mapq_median": 60.0,
        "tumor_ref_reads_mq60": "32/38", "tumor_alt_reads_mq_lt60": "3/3",
        "alt_strand_fwd_rev": "2/1", "strand_fisher_p": 0.56,
        "tumor_alt_distinct_fragment_starts": "3/3",
        "tumor_alt_reads_with_softclip": 0, "tumor_alt_nm": [1, 1, 3],
        "tumor_alt_within_5bp_of_end": "1/3",
        "normal_depth": 39, "normal_alt_count": 1, "normal_alt_bq": 11, "normal_alt_mapq": 13,
        "normal_nonref_count": 2, "normal_r1_nonref": 0,
        "hypergeometric_p_alt_all_submq60_given_real": 0.002,
        "flank_mean_noncons_frac_tumor": 0.0026, "flank_mean_noncons_frac_normal": 0.0007,
        "phantom_high_bq_calls_in_window": 2,
        "xa_paralog": "chr15:74727384",
        "all_nonref_reads_read2_in_both_samples": 5,
    },
}

adj = {
    "reasoning_trace": (
        "STEP 1 - Ran the shared extractor on chr2:73231720 C>G. TUMOR: depth 38, 35 C / 3 G "
        "(VAF 7.9%). Alt reads: BQ 32/32/42, MQ 40/43/55, 2 fwd + 1 rev (Fisher p=0.56), "
        "NM 1/1/3, no softclips, 3/3 distinct fragment starts, 0 duplicates, 1/3 within 5bp of "
        "a read end. NORMAL: depth 39, 37 C / 1 G / 1 T; the G read has BQ11, MQ13 and an 11bp "
        "softclip, the T read BQ11 - both are read-quality junk, so the normal supports no "
        "usable alt signal and the locus is not germline. fisher tumor-vs-normal alt fraction "
        "p=0.36 (3/38 vs 1/39), so normal depth does not exclude a low-VAF variant either. "
        "\nSTEP 2 - Read the extractor copy and wrote VAR0031_context.py to add features: "
        "per-base mismatch profile +/-30bp, alt-read fragment detail, mate support. Found R1/R2 "
        "split at the locus: TUMOR R1=18 (all C), R2=20 (17 C, 3 G); NORMAL R1=21 (all C), R2=18 "
        "(16 C, 1 G, 1 T). Every single non-reference call in BOTH samples is on read2 (5/5), "
        "while R1/R2 coverage is balanced (18/20, 21/18). Under the real-variant hypothesis the "
        "3 alt reads would be R1/R2 at random (P(all R2)~0.135); background miscalls in this "
        "window are themselves 74% R2, so this is only mild-moderate evidence - but it is "
        "directionally an artifact signature. \nSTEP 3 - Checked that the alt reads have no "
        "confounding local context: no softclips on alt reads, no other mismatches within 10bp "
        "of the locus on any alt read, no I/D ops within 20bp of the locus, mates of all 3 "
        "fragments start outside the locus (no overlap, so no mate-base confirmation possible), "
        "all pairs proper, no duplicates, 2 lanes and 3 tiles among the 3 fragments. An early "
        "read of my flank profile suggested recurrent T/A miscalls shared between tumor and "
        "normal at 73231710/73231747; re-checking showed those are consensus positions (T called "
        "32/35 tumor, 26/27 normal; A called 36/38 and 48/50), NOT error sites, so the window "
        "background is genuinely low (mean non-consensus 0.26% tumor, 0.07% normal; 23 miscalls "
        "in the window, 21 of them BQ<=22). \nSTEP 4 - The decisive check. The only miscalls with "
        "BQ>=25 anywhere in the window are: the 3 tumor locus G calls (32,32,42), a second G "
        "(BQ32) at 73231771 from the same NM=3 read that calls the locus G (its locus call 1bp "
        "from the read start, its 73231771 call 3bp from the read end - a read with confident "
        "phantom Gs at both ends), and a G with BQ84 (!) at 73231747 in the NORMAL on an MQ52 "
        "read where the consensus in both samples is A. That last call is proof that "
        "confident-but-wrong base calls occur on low-placement-confidence reads in this window. "
        "Cross-checking MAPQ: 32/38 tumor reads at the locus are MQ60; the pileup has only 6 "
        "reads below MQ60 (59,55,43,40,40,33) and ALL THREE alt reads are among them "
        "(hypergeometric P~0.002 that a real variant's 3 reads all land on ambiguous "
        "placements). In the normal the only sub-MQ60 read is the junk G read (MQ13). One "
        "reference read carries an XA alternate placement to chr15:+74727384, and the "
        "51bp consensus (TCCTCCCACCTTGGCTTACCAAAGTCCTGGGATTACAGGCGTGAGCCACCG, GC 58.8%) is a "
        "GC-rich canonical repeat-element motif - a paralogous repeat family is present, so "
        "MQ 40-55 means real placement ambiguity, not noise on an otherwise unique site. "
        "\nSTEP 5 - Weighing. For real: both strands, BQ>=32 on all 3, 3 distinct fragments in "
        "2 lanes/tiles, no clips/indels, and 2 of the 3 alt reads are otherwise perfectly clean "
        "(NM=1). For artifact: alt support sits entirely on placement-ambiguous sub-MQ60 reads "
        "(P~0.002 under real) in a repeat-family context with an XA-tagged chr15 paralog; the "
        "data demonstrate high-BQ phantom calls on exactly such reads (BQ84 phantom in the "
        "normal); one alt read shows two confident phantom Gs at both read ends (NM=3); all 5 "
        "non-ref calls in both samples are read2-only. The cleanest real-variant counterweight "
        "is the two NM=1 reads, but BQ and NM say nothing about WHERE a read was placed - "
        "misaligned reads keep their base qualities. The balanced-fragment, both-strand "
        "appearance is exactly what misplacement produces, since the misplaced reads come from "
        "different molecules. I judge this an artifact of ambiguous-placement reads (plus a "
        "read2-associated error component), not a somatic SNV. p_real 0.20, confidence medium: "
        "the two clean NM=1 alt reads are the reason I do not go lower or to high confidence; "
        "confirmatory evidence (e.g. a unique-placement read at this locus or UMI/fragment "
        "cross-check) would be needed to flip the call."
    ),
    "verdict_object": verdict,
}

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0031/adjudication.json"
json.dump(adj, open(OUT, "w"), indent=2)
print("adjudication.json written")