#!/usr/bin/env python
"""Merge derived features into evidence.json and write adjudication.json."""
import json

ev = json.load(open("evidence.json"))

ev["derived_features"] = {
    "note": ("Features computed from a modified local copy (VAR0152_extractor.py / custom scripts)."
             " Per-read bases were validated by explicit cigar walk; this BAM's "
             "get_reference_sequence() slice is shifted +1 relative to its own MD tags, so MD "
             "tags + cigar walk + query_sequence were used as the authoritative reference."),
    "local_reference_consensus_1based": {
        "17903630": "A", "17903631": "T", "17903632": "G", "17903633": "T",
        "17903634": "T", "17903635": "G", "17903636": "G", "17903637": "G",
        "17903638": "T", "17903639": "A", "17903640": "A",
        "context": "site sits just downstream of an ~17-18bp homopolymer A-run "
                   "(ref ~17903613-17903629), inside a soft-masked low-complexity stretch"},
    "register_artifact_signature": {
        "description": ("1nt register/confusion artifact: reference T at 17903631 is called by "
                        "ZERO reads in either sample; reads fall into shifted registers "
                        "(many reverse reads carry 2-21bp soft clips to fix the register)."),
        "tumor_base17903631": {"C_f": 27, "C_r": 16, "A_f": 1, "T_ref_calls": 0, "n_spanning": 47},
        "normal_base17903631": {"C_f": 7, "C_r": 11, "A_f": 11, "A_r": 10, "T_ref_calls": 0,
                                "n_spanning": 40},
        "fwd_reads_carrying_C_17903631_and_G_17903638__tumor": 4,
        "fwd_reads_carrying_C_17903631_and_T_17903638__tumor": 20,
        "fwd_reads_carrying_C_17903631_any__normal": 7,
        "normal_reads_with_G_17903638": 0},
    "alt_read_cohort": {
        "n": 4, "unique_query_names": 4, "distinct_reference_starts": 2,
        "mismatch_pattern_shared": "all 4 carry T->C at 17903631 (the register signature) in "
                                   "addition to T->G at 17903638",
        "bq_at_site": [11, 11, 37, 11],
        "mapq_at_site": [40, 40, 51, 60],
        "cigars": ["55M1S", "55M", "1S45M8S", "1S52M"],
        "ref1based_starts": [17903595, 17903601, 17903601, 17903601],
        "strand": ["F", "F", "F", "F"],
        "all_within_12_17bp_of_read_3p_end": True,
        "extra_lowBQ_mismatches_in_reads": ["17903600 G->A (bq42)", "17903647 T->A (bq11)",
                                            "17903633 T->G (bq22)"]},
}
json.dump(ev, open("evidence.json", "w"), indent=2)

reasoning_trace = """STEP-BY-STEP REASONING TRACE (blind, read-level only)

1. Extractor run (shared script, --out evidence.json): TUMOR depth 48 (51 total), ref 42,
   alt 4, read-VAF 0.087; NORMAL depth 39, ref 38, alt 0 (0/39). First-pass features already
   flagged: alt strand 4/0 f/r; alt BQ median 11 with 3/4 below BQ20; all 4 alt reads within
   30bp of a read end (distances 12-17bp, 0 within 5bp); NM median 2.5 (max 4); 3/4 alt reads
   soft-clipped; only 2 distinct fragment starts among 4 alt reads. No MQ0. SB Fisher p=0.28
   (weak by itself at n=4).

2. Because the extractor compares the raw SEQ letter to ref/alt, I verified base calls with a
   custom copy and explicit cigar walks (my scripts in this workdir; the shared script was not
   modified). Confirmed: 4 forward-strand G reads at 17903638, all primary, MQ 40/40/51/60,
   4 unique query names (not duplicates), start positions 17903595 x1 and 17903601 x3.

3. Discovered a pervasive LOCAL REGISTER/ALIGNMENT ARTIFACT spanning the site:
   - Reference has an ~17-18bp homopolymer A-run at ~17903613-17903629 immediately upstream of
     the locus, inside a soft-masked (low-complexity) stretch.
   - At the adjacent position 17903631 the reference base is T, yet ZERO reads in the TUMOR
     (0/47) and ZERO in the NORMAL (0/39) call T. Tumor: C 43/47. Normal: C 18, A 21.
     A real sequence difference vs reference cannot behave like this; it is a 1nt register
     confusion caused by the A-run, with many reverse reads carrying 2-21bp soft clips to fix
     their register.
   - get_reference_sequence() slices in this BAM are shifted +1 relative to their own MD tags,
     which I diagnosed and bypassed (used MD tags + cigar walk + SEQ). MD tags agree across
     strands and across tumor/normal.

4. The candidate's alt reads are NOT independent clean evidence:
   - All 4 G reads carry the register signature T->C at 17903631 in the same 8bp window, plus
     additional low-BQ mismatches (e.g. G->A at 17903600, T->A at 17903647, T->G at 17903633)
     and soft clips; 3 of 4 carry the G at BQ 11 only.
   - All 4 alt bases fall 12-17bp from the read 3' end (55-56bp aligned spans); all forward
     strand; 2 distinct start positions for 4 reads.
   - 20 tumor forward reads carry the SAME register signature (C@17903631) but call T at
     17903638; 7 normal forward reads carry C@17903631 and NONE calls G (0/39 normal).

5. Integration: a real somatic SNV at ~8.7% VAF should look like 4 independent high-quality
   reads. Instead this allele exists only inside the misregistered read cohort, at BQ 11 in
   3/4 reads, clustered 7bp from the register-signature mismatch, near read ends, with
   soft clips, from only 2 start positions, while 39 well-covering normal reads (same
   artifact context present) have zero G. At 4 alt reads, absence of strand bias significance
   or MQ0 is not exculpatory. Every artifact mode flagged by the SOP (strand skew, low BQ,
   end proximity, misalignment/soft-clip burden, few fragments, register confusion) is present
   simultaneously and co-located with the homopolymer.

DECISION: artifact (misalignment/register confusion in a soft-masked homopolymer context).
Express residual uncertainty via p_real = 0.12, confidence medium."""

verdict_object = {
    "variant_id": "VAR0152",
    "verdict": "artifact",
    "p_real": 0.12,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt 4/48 reads (VAF 0.087), all 4 forward strand (0 on 17 reverse-strand reads spanning the site)",
        "3 of 4 alt calls at BQ 11 only (median 11) vs ref median BQ 37",
        "all 4 alt reads 12-17bp from read 3' end and 3/4 soft-clipped; NM median 2.5",
        "all 4 alt reads also carry T->C at 17903631, where 0/47 tumor and 0/39 normal reads match reference T (A-register confusion at an ~18bp homopolymer)",
        "normal 0/39 alt reads and only 2 distinct alt fragment starts"
    ],
    "justification": (
        "Only 4 forward reads (VAF 0.087) support G, from 2 distinct starts, 12-17bp from the "
        "3' read end, soft-clipped in 3/4, with NM median 2.5 and BQ 11 in 3/4. Every one of "
        "the 4 also carries T->C at 17903631, 7bp upstream, inside a soft-masked homopolymer "
        "A-run region where a 1nt register confusion is operating: reference T at 17903631 is "
        "called by none of 47 tumor and none of 39 normal reads, and many reverse reads use "
        "2-21bp soft clips to fix their register. The G allele exists only inside this "
        "misregistered cohort; 20 tumor and 7 normal forward reads with the same signature call "
        "reference T. Normal has 0/39 G. This is a misalignment artifact, not a real somatic SNV."
    ),
    "key_features": {
        "tumor_depth": 48, "tumor_ref": 42, "tumor_alt": 4, "tumor_vaf": 0.087,
        "normal_depth": 39, "normal_alt": 0, "normal_vaf": 0.0,
        "alt_strand_fwd_rev": "4/0", "strand_bias_fisher_p": 0.28098,
        "alt_bq_median": 11.0, "alt_bq_lt20_fraction": 0.75, "ref_bq_median": 37.0,
        "alt_mapq_median": 45.5, "alt_mapq_lt20": 0, "alt_mapq0": 0,
        "alt_readend_dist_median": 14.5, "alt_within_5bp_of_end_fraction": 0.0,
        "alt_within_30bp_of_end_fraction": 1.0,
        "alt_nm_median": 2.5, "alt_softclipped_fraction": 0.75,
        "alt_distinct_fragment_starts": 2, "alt_frac_distinct_starts": 0.5,
        "register_signature_nonref_t_17903631_reads_tumor": "43/47",
        "register_signature_nonref_t_17903631_reads_normal": "39/39",
        "alt_reads_all_carry_register_signature": True,
        "tumor_fwd_reads_C31_T38": 20, "normal_fwd_reads_C31_nonG": 7,
        "ref_homopolymer_Arun_upstream": "~17903613-17903629",
        "site_ref_per_MD_consensus": "T"
    }
}
json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object},
          open("adjudication.json", "w"), indent=2)
print("written: evidence.json (updated with derived_features), adjudication.json")
json.load(open("adjudication.json")); json.load(open("evidence.json")); print("both valid JSON")
