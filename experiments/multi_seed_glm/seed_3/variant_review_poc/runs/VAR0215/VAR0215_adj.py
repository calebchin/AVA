import json
reasoning = """STEP 1 - Setup and primary extraction.
Ran the shared extractor on chr16:35201211 T>C (tumor+normal), output to evidence.json.
TUMOR: depth 75 (78 incl. duplicates filtered in primary), ref 68, alt 7, VAF 0.0933,
strand(f/r of alt) 0/7, Fisher SBp=0.00519, alt BQ median 42 min 37, alt MQ 60 all,
MQ0=0, near-end(<=5bp) 1/7, NM median 1 (max 1), softclip 0, distinct fragment starts 7/7,
duplicates 0, secondary/supplementary 0. NORMAL: depth 24, alt 0/24 (VAF 0.0).

STEP 2 - The single striking feature: complete strand bias.
All 7 alt reads are physically reverse-strand (is_reverse=True), while the 68 ref reads
split 38 forward / 30 reverse. A real somatic variant present in 7 of 68 fragments should
distribute across strands in proportion to fragment orientation (~44% forward here);
expected forward-strand alts ~3.9, and P(0 of 7 on reverse-dominated sample | real,
binomial p=0.44 fwd) = 0.017; the 2x2 Fisher p is 0.0052. Zero forward-strand tumor reads
(out of 38) carry the alternate. This is the classic one-orientation error signature.

STEP 3 - Test for a localized error context (modified-extractor follow-up).
I copied and modified the extractor (workdir copies VAR0215_context.py,
VAR0215_orient.py) to profile every position +/-100bp, splitting non-consensus bases by
read strand. Background: 15 non-consensus on 1559 forward slots and 17 on 1559 reverse
slots (~1.0-1.5% per base), spread as 1-2 reads at 23 scattered positions on both strands,
in both tumor and normal (7 normal positions, max 2 reads each at C/T->G flavors). There
is NO neighboring strand-restricted error cluster: the 7 read C calls at the candidate
(7-14x background) are isolated to a single position, so this is not a regional damage or
misalignment patch. A general per-orientation error propensity is also absent in the
window (reverse-space mismatch types are otherwise flat).

STEP 4 - Fragment-level checks: not a duplicate stack.
All 7 alt reads are distinct independent molecules: 7 distinct left-most alignments
(35201132-35201211), 7 distinct mate positions (35200702-35200945), 7 proper pairs, 0
duplicates/secondary/supplementary. The mate fragments map ~250-500bp away and none
overlap the locus, so there is no conflicting mate support. So the alt support is not PCR
duplicate amplification of one damaged molecule - the one-orientation restriction, if
artifactual, is orientation-driven rather than a single-molecule event.

STEP 5 - Read-quality features are all pristine (these do NOT rescue the strand bias).
Alt base quality 42 for 6/7 reads (one 37); alt MQ uniformly 60; NM=1 for every alt read
(the only mismatch in each read is the candidate itself); zero soft-clipping. Position
within read: 1/7 within 5bp of an end (that read starts exactly at the site, qpos=0, the
weakest of the seven); median distance to nearer end 23bp. All 7 share in-read context
CCTT/C/TTCA (raw read-oriented). These features rule out low-quality-base, low-MQ, and
end-misalignment mechanisms - they do not speak for or against an orientation-specific
base error.

STEP 6 - Normal exclusion is solid for germline but shallow.
0/24 normal reads with alt. A germline heterozygous variant is decisively excluded
(expected ~12 alt reads in 24; observed 0). A 9.3% somatic or mosaic allele would expect
~2.2 normal reads - observed 0 - weakly consistent with somatic, but 24x depth is too
shallow to exclude a small mosaic fraction.

STEP 7 - Synthesis and verdict.
Everything except strand bias looks like a well-behaved (possibly real) low-VAF SNV. But
strand bias is the one feature that a real variant should essentially never show this
extremely: 0/38 forward reads carry the alternate while 7/7 reverse reads do (p=0.0052),
and the neighborhood shows no damage-context or local error pattern that would instead
explain a real allele being masked on the forward strand (masking mechanisms would need
forward reads to be systematically wrong at this exact base in the opposite direction,
with no counterpart C calls at other positions). Orientation-restricted errors from the
fragment processing/library are the parsimonious explanation. Per the blind judging rubic
(strong strand bias -> artifact; and with only 7 alt reads I cannot upgrade on the basis
of clean BQ/MQ alone, since those are equally compatible with an orientation-specific
error), I call ARTIFACT, with real-tail probability remaining nonzero because the
per-read quality profile is impeccable and the fragment count is independently
distributed."""
verdict = {
    "variant_id": "VAR0215",
    "verdict": "artifact",
    "p_real": 0.15,
    "confidence": "medium",
    "decisive_features": [
        "alt strand split 0/7 forward/reverse (all 7 reverse) vs ref 38/30, Fisher p=0.00519",
        "0 of 38 forward-strand tumor reads carry alt; P(0/7 on one strand | real) ~0.017",
        "candidate excess 7 reads at 1 position vs window background 1-2 reads/position (15 f + 17 r mismatches over 1559 slots/strand), no neighboring strand-restricted cluster",
        "7 distinct fragment starts and 7 distinct mate positions, 0 duplicates - alt is 7 independent one-orientation molecules, not a single-molecule dup stack",
        "alt BQ median 42, alt MQ 60 all, NM=1 all, softclip 0: no other artifact signature; normal 0/24 alt"
    ],
    "justification": ("Seven tumor alt reads, all physically reverse-strand, with zero forward-strand "
        "alt support in 38 forward ref reads (Fisher p=0.0052; P(0/7 fwd | real, 0.44 rate)=0.017). "
        "My +/-100bp per-position, per-strand profile (modified extractor copy) shows background "
        "mismatch of 1-2 reads/position on both strands (15 f / 17 r over 1559 slots each) with no "
        "neighboring strand-restricted cluster, so the 7 same-strand calls are an isolated "
        "orientation-specific excess. Fragment support is 7 distinct starts with distinct mates "
        "(no dup stack). Other read metrics are pristine (BQ 42 x6, MQ 60, NM=1, softclip 0, "
        "1/7 near end) and normal is 0/24 - none of these overcomes complete one-strand "
        "restriction; verdict artifact, medium confidence."),
    "key_features": {
        "tumor_depth": 75, "tumor_alt_reads": 7, "tumor_vaf": 0.0933,
        "alt_strand_fwd": 0, "alt_strand_rev": 7,
        "ref_strand_fwd": 38, "ref_strand_rev": 30,
        "fisher_strand_p": 0.00519,
        "p_zero_fwd_alts_if_real": 0.0171,
        "alt_bq_median": 42.0, "alt_bq_min": 37.0, "alt_bq_lt20": 0,
        "alt_mapq_median": 60.0, "alt_mapq0": 0,
        "alt_nm_median": 1.0, "alt_softclip_reads": 0,
        "alt_within_5bp_of_end": 1, "alt_within_30bp_of_end": 5,
        "alt_distinct_fragment_starts": 7, "alt_distinct_mate_positions": 7,
        "alt_duplicates": 0, "alt_secondary_or Supplementary": 0,
        "window_positions_with_mismatches": 24,
        "window_mismatches_fwd_slots": 15, "window_mismatches_rev_slots": 17,
        "window_base_slots_per_strand": 1559,
        "neighborhood_max_other_position_mismatch": 2,
        "normal_depth": 24, "normal_alt_reads": 0, "normal_vaf": 0.0,
        "bam_orientation_convention": "reverse reads stored reference-oriented; is_reverse is physical strand"
    }
}
json.dump({"reasoning_trace": reasoning, "verdict_object": verdict}, open("adjudication.json", "w"), indent=2)
print("wrote adjudication.json")
