#!/usr/bin/env python
"""Merge derived read-level features into evidence.json and write adjudication.json
for VAR0111 chr1:28190250 G>A. Only touches files inside this workdir."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(HERE, "evidence.json")) as fh:
    ev = json.load(fh)
with open(os.path.join(HERE, "VAR0111_supp.json")) as fh:
    supp = json.load(fh)

ev["derived"] = {
    "analysis_scripts": ["VAR0111_extractor.py", "VAR0111_fragments.py", "VAR0111_errmass.py", "VAR0111_origin.py"],
    "summary": {
        "tumor_vs_normal_alt": {"tumor_alt": 5, "tumor_depth": 70, "normal_alt": 2, "normal_depth": 70},
        "fisher_tumor_vs_normal_alt_counts_p": 0.4411,
        "tumor_error_mass_BQweighted": 0.29,
        "normal_error_mass_BQweighted": 0.27,
        "tumor_poisson_Pge5_given_error_mass": 1.3e-05,
        "normal_poisson_Pge2_given_error_mass": 0.0305,
        "locus_context_minus40plus40": "GATCCGCCTGCCTGGGCCTCAGAGTGCTGGGATTACAGGC[G/A]TGAGCCACCATGCCTGGCCAGATAACATTTCTTAGCACAT",
        "locus_in_repetitive_context": "context is Alu-consensus-like (C(T/A)GGGCCTCAGAGTGCTGGGATTACAGGC...): Alu element",
        "cigar_indels_within_25bp": "none in ref or alt reads (rule out SNV-next-to-indel artifact)",
        "ref_reads_starting_28190231_28190234": "tumor 12/65, normal 9/68 (start-position band is a benign background mode)",
    },
    "tumor_alt_fragments": [
        {"qname": "K00139:315:HKKFGBBXX:1:1202:19219:29480", "read": "r2(rev) 56M mapq60 bStart28190231", "bq": 22, "nm": 1, "note": "clean alignment, low BQ"},
        {"qname": "K00139:315:HKKFGBBXX:3:2209:30790:22870", "read": "r2(rev) 59M mapq60 bStart28190231", "bq": 37, "nm": 1, "note": "clean, no flags"},
        {"qname": "K00139:315:HKKFGBBXX:3:1208:20782:19248", "read": "r2(+fw) 47M6S mapq40 bStart28190233", "bq": 42, "nm": 1, "note": "SOFT-CLIPPED, mapq40; overlapping mate (r1 rev, covering locus, BQ42) calls REF G -> contradictory fragment"},
        {"qname": "K00139:315:HKKFGBBXX:1:2212:27755:42859", "read": "r2(rev) 75M mapq60 bStart28190233", "bq": 22, "nm": 1, "note": "clean alignment, low BQ"},
        {"qname": "K00139:315:HKKFGBBXX:3:2108:16844:45408", "read": "r2(rev) 50M mapq44 bStart28190234", "bq": 32, "nm": 1, "note": "clean, mild mapq"},
    ],
    "normal_alt_fragments": [
        {"qname": "K00139:316:HKKGKBBXX:1:2112:22030:19442", "read": "r1(rev) 62M mapq60 bStart28190231", "bq": 11, "nm": 2, "note": "noisy read: BQ11 and a second mismatch"},
        {"qname": "K00139:316:HKKGKBBXX:3:1212:30638:33541", "read": "r2(+fw) 5S52M mapq40 bStart28190231", "bq": 42, "nm": 1, "note": "SOFT-CLIPPED mapq40, same signature class as tumor softclip alt read; mate does not cover locus"},
    ],
    "end_position_check": {
        "alt_end_dist_tumor": [18, 18, 16, 16, 15],
        "alt_frac_from_read_end_tumor": [0.32, 0.31, 0.30, 0.21, 0.30],
        "ref_reads_frac_from_end_in_0.2_0.3_tumor": "38/65",
        "conclusion": "no alt-specific end clustering; matches background mode",
    },
    "strand_check": "tumor alt 1F/4R vs ref 21F/44R (consistent with strand background); SB fisher p=1.0",
}

with open(os.path.join(HERE, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)

reasoning_trace = """STEP 1 - Core pileup (extractor): TUMOR depth 70, ref 65, alt 5 (VAF 7.1%), alt on both
strands (1 fwd / 4 rev, SB Fisher p=1.0), alt BQ median 32 / min 22 with 0 reads BQ<20,
alt MQ median 60, MQ0=0, no alt read within 5bp of read end, NM median 1 (max 1),
5 alt reads over 3 distinct ref_starts, 0 duplicates. NORMAL depth 70, ref 68, alt 2
(VAF 2.9%), alt BQ 26.5 median / 11 min (1 read BQ<20), NM max 2, 2 distinct starts.

STEP 2 - Statistical test of the tumor/normal split: 5/70 vs 2/70, Fisher exact
p=0.4411. The tumor has NO statistically significant excess of alt reads over the
matched normal. For a real 7%-VAF somatic variant with ~0.3% background error, the
normal would be expected to show ~0 alt reads; observing 2 is already unlikely
(P=0.03 against the BQ-weighted error model). Both samples thus show an excess of A
at this position, which points to a locus-level systematic error rather than a
tumor-specific change.

STEP 3 - Error-mass model (sum of 10^(-BQ/10) over the pileup): 0.29 expected
erroneous bases in tumor and 0.27 in normal. Observed non-ref bases: 5 and 2. Even at
face value these are 17x and 7x the calibrated error expectation, i.e. the locus is a
hotspot of context-dependent error (base quality calibration does not capture it),
not a single clean mutation event.

STEP 4 - Fragment-level inspection (VAR0111_fragments.py): the 5 tumor alt reads come
from 5 distinct fragments. One (47M6S, mapq 40) is soft-clipped and DISAGREES with its
own overlapping mate: the mate read (r1, reverse, covering the locus at BQ42) calls
REF (G). Two others sit at BQ22 - well below the ref median BQ of 42. Only 2 of 5
(BQ37 MQ60 59M; BQ32 MQ44 50M) are fully clean. The normal's 2 alt reads both carry
artifact signatures: one is BQ11 with NM=2 (an extra mismatch beyond the variant), the
other is soft-clipped 5S with mapq 40 - the SAME signature class as the tumor's
soft-clipped alt read (both forward, 5-6S, mapq40, BQ42, variant ~16-23bp into the
read), indicating a shared systematic misread class present in both samples.

STEP 5 - Position/origin checks (VAR0111_origin.py): all 5 tumor alt reads carry the
base at read-start offset 15-18bp, but this exactly matches a background mode (12/65
ref reads also start at 28190231-28190234), so it is NOT alt-specific end clustering.
Fraction-from-read-end for alt reads (0.21-0.32) sits inside the ref background
(38/65 ref reads at 0.2-0.3). No indels in CIGARs within +/-25bp of the locus,
excluding a SNV-next-to-indel artifact. NM=1 on all tumor alt reads, so they are
otherwise well-aligned.

STEP 6 - Sequence context (VAR0111_errmass.py): the +/-40bp context
GATCCGCCTGCCTGGGCCTCAGAGTGCTGGGATTACAGGC[G/A]TGAGCCACCATG... matches the Alu
consensus (...CCTGCCTGGGCCTCAGAGTGCTGGGATTACAGGC...). An Alu element is exactly the
setting where multi-copy paralogous alignment and systematic context errors produce
low-level spurious SNV support in both tumor and normal.

STEP 7 - Integration: positive for real: both strands, 5 distinct fragments, 2 fully
clean BQ>=32/MQ>=44 reads with NM=1. Against real: (a) no significant tumor-vs-normal
separation (p=0.44); (b) normal itself carries an alt excess over the error model
(P=0.03), with both normal alt reads artifact-flagged; (c) the identical soft-clip
mapq-40 alt-read signature appears in BOTH samples; (d) one tumor alt read is
contradicted by its own mate; (e) 2/5 tumor alt reads are BQ22, far below the ref
median of 42; (f) the locus sits in an Alu repeat. Weighted together, the
tumor-specific content is at most 2 clean reads, which is weak positive evidence at a
locus demonstrably producing systematic alt-base noise in both samples.

VERDICT: artifact. p_real = 0.18 (residual probability reflects the two fully clean
tumor alt reads and the low count sizes). Confidence: low - with n=5 alt reads this
cannot be resolved more sharply from reads alone."""

verdict_object = {
    "variant_id": "VAR0111",
    "verdict": "artifact",
    "p_real": 0.18,
    "confidence": "low",
    "decisive_features": [
        "tumor vs normal alt counts 5/70 vs 2/70, Fisher p=0.44 (no significant excess)",
        "error-mass model: 0.27 expected vs 2 observed alt reads in normal, P=0.03 (systematic locus error, both samples)",
        "2/5 tumor alt reads at BQ=22 vs ref median BQ 42; one alt read contradicted by its overlapping mate (mate calls REF G at BQ42)",
        "soft-clipped mapq-40 alt read signature present in BOTH samples (tumor 47M6S, normal 5S52M)",
        "locus context matches Alu consensus (...ATTACAGGC[G/A]TGAGCCACCATG...)",
    ],
    "justification": "Tumor shows 5/70 alt reads (~7% VAF) vs 2/70 in normal (Fisher p=0.44) - no significant tumor excess. A BQ-weighted error model predicts 0.29/0.27 alt reads; observing 5 and 2 shows a systematic locus error hitting both samples, not a tumor-specific change. Fragment-level check: one tumor alt read is soft-clipped (6S, MQ40) and contradicted by its own overlapping mate (REF at BQ42); 2 of 5 are BQ22 vs ref median 42. The normal's two alt reads are also artifact-flagged (BQ11/NM2; 5S/MQ40 - same signature as the tumor soft-clip read). No indels nearby and no alt-specific end clustering, but the locus sits in an Alu-consensus repeat. Tumor-specific clean support is only 2 reads (BQ37/32, MQ60/44, NM=1) - weak at a noisy repeat locus. Calling artifact.",
    "key_features": {
        "tumor_depth": 70,
        "tumor_alt_reads": 5,
        "tumor_vaf": 0.0714,
        "normal_depth": 70,
        "normal_alt_reads": 2,
        "normal_vaf": 0.0286,
        "fisher_tumor_vs_normal_p": 0.4411,
        "tumor_alt_strand_fwd_rev": "1/4",
        "strand_bias_fisher_p": 1.0,
        "tumor_alt_baseq_median": 32.0,
        "tumor_alt_baseq_min": 22.0,
        "tumor_ref_baseq_median": 42.0,
        "tumor_alt_mapq_median": 60.0,
        "tumor_alt_mapq0": 0,
        "tumor_alt_nm_median": 1.0,
        "tumor_alt_near_end_5bp": 0,
        "tumor_alt_frac_distinct_starts": 0.6,
        "tumor_alt_duplicate_reads": 0,
        "tumor_alt_softclipped_reads": 1,
        "normal_alt_baseq_median": 26.5,
        "normal_alt_baseq_min": 11.0,
        "normal_alt_baseq_lt20": 1,
        "normal_alt_softclipped_reads": 1,
        "tumor_error_mass_BQweighted": 0.29,
        "normal_error_mass_BQweighted": 0.27,
        "normal_alt_excess_vs_error_model_p": 0.0305,
        "tumor_fragment_mate_contradiction": 1,
        "cigar_indels_within_25bp": 0,
        "context_Alu_like": 1,
    },
}

with open(os.path.join(HERE, "adjudication.json"), "w") as fh:
    json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object}, fh, indent=2)

print("wrote", os.path.join(HERE, "evidence.json"), "and", os.path.join(HERE, "adjudication.json"))