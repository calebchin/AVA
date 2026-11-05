#!/usr/bin/env python
# Rebuild adjudication.json with properly escaped reasoning_trace (single string, \n escapes)
import json, os

WORKDIR = os.path.dirname(os.path.abspath(__file__))

trace = """VAR0044 chr22:30118352 A>G. Extractor run on tumor+normal; two custom copies added in this workdir (noted in evidence.json derived_by_subagent): VAR0044_probe.py (QNAME/flag/mate dump for alt reads, duplicate+secondary-filtered pileup; internal fix of pysam attribute mate_unmapped -> mate_is_mapped) and VAR0044_reshape.py ((strand x end-distance-bucket x called-base) table).

STEP 1 -- Tumor pileup. Depth 91, ref 84 / alt 7 / other 0, read-VAF 7.7%. Alt MAPQ uniformly 60 (no mapping problem), no softclipping on alt reads, no flagged duplicates. On the surface this looks like a credible low-VAF SNV.

STEP 2 -- Strand behavior. All 7 alt reads are reverse strand (0 fwd / 7 rev) while ref reads are balanced (47 fwd / 37 rev): Fisher strand-bias p = 0.0047. For a real 7.7%-VAF variant with a balanced ref pileup, P(7/7 same strand) ~ 0.008. This alone is strong artifact evidence.

STEP 3 -- Position in read. The alt G sits 2-24 bp from the read 3' end in every alt read: median end_dist = 2, 4/7 within ~3 bp of the end, 7/7 within 24 bp (57% / 100% near-end fractions). Ref reads mostly span the fragment interior (49/84 within 30bp or more of their alignment-block end on my reshape metric; 48 of 84 ref reads >30bp). Four independent alt molecules (all distinct QNAMEs, distinct mate starts, so not one duplicated fragment) converge on start 30118350 with the variant base at identical end_dist 3. Evidence pinned in terminal cycles is a classic systematic context/end-misalignment artifact pattern.

STEP 4 -- Base quality. Alt BQ median 32 but 3/7 alt reads (43%) carry BQ = 11, while ref BQ median is 42 (mean 36.8). Roughly half the alt support is low-reliability; the better-quality alt calls (32-37) are exactly the ones 2-3bp from the read end.

STEP 5 -- Mismatch burden. NM on alt reads range 1-3 (median 2); no softclipping. Mild, consistent with noisy reads rather than gross misalignment.

STEP 6 -- Normal comparison. After duplicate/secondary filtering the normal alt evidence collapses to a single read at depth 52 (raw extractor view: 2 reads, both same start 30118345, one flagged duplicate, one with 25bp softclip) -- at most 1-2 independent molecules, reverse-strand-only, with 3 additional other-base reads. A true germline het would be ~50%; a true somatic should be absent. This thin single-strand normal signal is consistent with low-level background error of the same artifact character and undermines confident 'absent in normal' support.

STEP 7 -- Integration. Every alt-specific signature clusters on the artifact side: single strand (p=0.005), terminal-cycle localization (57-100% near end), 43% low BQ at/near read ends, 4/7 molecules converging on identical start + end-distance, 1-molecule normal representation. No signature a real variant would predictably show (bidirectional support, mid-read position, uniform BQ, absence in normal) is observed. With 7 alt reads, absence of one artifact signature alone would be weak evidence; here multiple independent artifact mechanisms converge.

CONCLUSION: technical artifact, not a real somatic SNV. p_real = 0.07 (residual probability that a genuine ~7.7%-VAF subclonal variant happens to be carried entirely by reverse-strand terminal-cycle reads with absent forward-strand support and thin normal representation). Confidence high."""

verdict = {
    "variant_id": "VAR0044",
    "verdict": "artifact",
    "p_real": 0.07,
    "confidence": "high",
    "decisive_features": [
        "7/7 alt reads reverse strand vs 47f/37r ref (Fisher p=0.0047)",
        "4/7 alt reads have G 2-3bp from read 3' end; 7/7 within 24-30bp",
        "3/7 alt reads at BQ=11 vs ref median BQ=42",
        "4 independent alt reads share start 30118350 at end_dist=3",
        "normal alt evidence is 1 molecule after dup-filter (raw 2/52, one flagged duplicate, one 25bp-softclipped)"
    ],
    "justification": "IGV-style read: tumor depth 91 with 7 reverse-strand alt reads (VAF 7.7%) but 0 forward-strand alts against a balanced ref pileup (47f/37r), Fisher p=0.0047. The alt G sits in terminal read cycles in all 7 molecules (median end_dist 2; 57% within 5bp, 100% within 30bp), four independent molecules share start 30118350 with the variant base 3bp from the read end, and 43% of alt calls are BQ=11 versus ref median 42. Normal alt support collapses to a single distinct molecule at 52x (1 flagged duplicate, one 25bp-softclipped read). MAPQ is uniformly 60 so this is not misalignment, but convergent strand bias + end-of-read localization + fractional low BQ is the signature of a systematic end-cycle/context error, not a real 7.7%-VAF somatic SNV.",
    "key_features": {
        "tumor_depth": 91,
        "tumor_alt_count": 7,
        "tumor_vaf": 0.0769,
        "tumor_alt_strand_fwd": 0,
        "tumor_alt_strand_rev": 7,
        "tumor_strand_bias_fisher_p": 0.00473,
        "tumor_alt_baseq_median": 32.0,
        "tumor_alt_baseq_min": 11.0,
        "tumor_alt_baseq_lt20_count": 3,
        "tumor_ref_baseq_median": 42.0,
        "tumor_alt_mapq_median": 60,
        "tumor_alt_mapq0_count": 0,
        "tumor_alt_end_dist_median": 2.0,
        "tumor_alt_end_dist_max": 24.0,
        "tumor_alt_within_5bp_of_end": 4,
        "tumor_alt_within_30bp_of_end": 7,
        "tumor_alt_nm_median": 2.0,
        "tumor_alt_nm_max": 3.0,
        "tumor_alt_softclipped_reads": 0,
        "tumor_alt_distinct_qnames": 7,
        "tumor_alt_distinct_fragment_starts": 4,
        "tumor_alt_reads_sharing_start_30118350": 4,
        "tumor_flagged_duplicates_on_alt": 0,
        "normal_depth": 52,
        "normal_alt_count_raw": 2,
        "normal_alt_distinct_fragment_starts": 1,
        "normal_alt_after_dup_filter": 1,
        "normal_alt_strand_rev": 1,
        "normal_alt_baseq_median": 42.0,
        "normal_alt_softclipped_reads": 1,
        "normal_other_base_reads_dupfiltered": 3
    }
}

out = {"reasoning_trace": trace, "verdict_object": verdict}
with open(os.path.join(WORKDIR, "adjudication.json"), "w") as f:
    json.dump(out, f, indent=2)
print("adjudication.json rewritten; verifying...")
chk = json.load(open(os.path.join(WORKDIR, "adjudication.json")))
print("keys:", sorted(chk), "| verdict:", chk["verdict_object"]["verdict"], chk["verdict_object"]["p_real"])