import json

REASONING = """STEP 1 - Run the shared extractor exactly as specified on chr1:80976639 A>C and save
evidence.json. Result: TUMOR depth=50, ref=42, alt=8 (VAF 0.16); NORMAL depth=61, ref=61,
alt=0 (VAF 0.0).

STEP 2 - Tumor alt-allele quality profile (from the 8 alt reads in the per-read table):
  - Base quality: median 42, min 37; no alt base with BQ<20. Indistinguishable from ref
    reads (median 42).
  - Mapping quality: all 8 alt reads at MQ60 (min 60, median 60); MQ0=0, none below 20.
    Ref reads are also all MQ60, so no mapping-quality differential that would hint at a
    mappability artifact at this locus.
  - Alignability/misalignment: NM=1 for all 8 alt reads (median 1, max 1), softclip=0 reads.
    Since the locus is a clean A in the reference pileup, a single NM=1 is exactly the alt
    base itself: no alt read carries any additional mismatch. Ref reads in the tumor are
    39x NM=0 / 3x NM=1, so the alt reads are not an outlier cluster of badly aligned reads.
  - Secondary/supplementary reads and duplicates: 0 among alt reads; all 8 proper pairs.

STEP 3 - Strand support and end-position structure:
  - Strand split of alt reads 5 forward / 3 reverse; ref reads 26F/16R. Fisher strand-bias
    p = 1.0 (the 5:3 split is what a balanced allele would give); no strand bias.
  - Fragment diversity: 8 alt reads from 8 distinct fragment start positions
    (80976518, 80976520, 80976527, 80976556, 80976579, 80976605, 80976615, 80976626), i.e.
    alt_frac_distinct_starts = 1.0 with 0 duplicates. This is NOT a duplicate PCR stack.
  - Read position: distance-to-read-end median 20.5 (max 55). Only 1/8 alt reads (12.5%)
    sits within 5bp of an end (that one has end_dist=1 and BQ37, the two lowest values in
    the table). The 7/8 "within 30bp" statistic spans a very wide window and the start
    positions are spread over >100bp, so this is spread support, not end-clustering.

STEP 4 - Matched-normal evidence:
  - 0/61 alt in the normal. The alt allele is completely absent from the matched normal at
    solid depth with equally high BQ/MQ ref reads (median BQ 42, all MQ60). This argues
    against a germline variant or a shared systematic artifact at this locus (an instrument
    or reference-mapping artifact would typically leave some trace in the normal too).

STEP 5 - Custom derived checks (my copy of the extractor's helper logic, run from my own
directory; I only fixed the helper's data-dir path and added a per-read CIGAR walk):
  - Base counts via pysam count_coverage: TUMOR A=42, C=8, G=0, T=0; NORMAL A=61, C=0,
    G=0, T=0. Confirms the extractor counts and shows zero other-base noise in either
    sample (no mixed-base artifact smear).
  - NM histograms: tumor alt reads NM=1 in 8/8; tumor ref reads 39x NM=0 / 3x NM=1;
    normal ref reads 57x NM=0 / 3x NM=1 / 1x NM=4. The alt reads' single mismatch is the
    variant base itself; no alt read carries extra mismatches (misalignment would show
    elevated NM plus soft-clipping, which is absent).
  - 3' flanking base on spanning reads is C in 50/50 tumor and 60/60 normal reads, i.e.
    the local sequence context is homogeneous and cleanly alignable in both samples.

STEP 6 - Integration / IGV-style judgement:
  Every artifact signature the extractor can detect is clean here: no strand bias (p=1.0),
  no low BQ (min 37), no low MQ (all 60), no end-clustering (1/8 within 5bp), no mismatch
  or soft-clip burden (NM=1 = the variant only, 0 softclipped), no duplicate/fragment
  stacking (8/8 distinct starts, 0 dup), and full absence in the normal (0/61). The variant
  allele count is small (8 reads, VAF 0.16), and at such low counts the absence of visible
  artifact signatures is not by itself strong positive evidence; but here the evidence is
  not merely "absence of artifacts" - every category is checked, both strands and 8
  independent fragments support the allele, and the matched normal is completely clean at
  depth 61. That pattern is characteristic of a genuine low-VAF heterozygous somatic SNV.

CONCLUSION - verdict=real, p_real=0.92 (held slightly below 0.95 only because 8 alt reads
is a modest amount of evidence and one alt read touches a read end), confidence=high.
"""

VERDICT = {
    "variant_id": "VAR0068",
    "verdict": "real",
    "p_real": 0.92,
    "confidence": "high",
    "decisive_features": [
        "normal alt=0/61 (vaf 0.0)",
        "tumor VAF 0.16 (8 alt/50 depth) from 8/8 distinct fragment starts, 0 duplicates",
        "alt strands 5 fwd/3 rev, Fisher SBp=1.0 (no strand bias)",
        "alt BQ median 42 min 37, alt MQ all 60 with MQ0=0",
        "alt reads NM=1 in 8/8 (only mismatch is the variant), softclip=0"
    ],
    "justification": "Tumor shows 8/50 alt (VAF 0.16) while the matched normal reads 0/61 alt, so the allele is absent from the normal at solid depth - not germline/shared. Alt support is balanced across strands (5F/3R, Fisher p=1.0) and comes from 8 distinct fragment start positions with 0 duplicate, secondary or supplementary reads. Alt base qualities are high (median 42, min 37) and all 8 alt reads map at MQ60 (MQ0=0). My derived check shows every alt read has NM=1 - the alt base is its only mismatch - with zero soft-clipping: no misalignment signature. One alt read sits 1bp from a read end; the other 7 spread across reads. Classic low-VAF somatic profile.",
    "key_features": {
        "tumor_depth": 50,
        "tumor_alt_count": 8,
        "tumor_ref_count": 42,
        "tumor_vaf": 0.16,
        "tumor_other_base_count": 0,
        "alt_strand_fwd": 5,
        "alt_strand_rev": 3,
        "strand_bias_fisher_p": 1.0,
        "alt_baseq_median": 42.0,
        "alt_baseq_min": 37.0,
        "alt_baseq_lt20": 0,
        "alt_mapq_median": 60.0,
        "alt_mapq_min": 60.0,
        "alt_mapq0_count": 0,
        "alt_nm_median": 1.0,
        "alt_nm_max": 1.0,
        "alt_nm_hist_alt_reads_all_1": 8,
        "tumor_ref_read_NM0_count": 39,
        "tumor_ref_read_NM1_count": 3,
        "alt_softclipped_reads": 0,
        "alt_within_5bp_of_end": 1,
        "alt_frac_near_end": 0.125,
        "alt_readend_dist_median": 20.5,
        "alt_readend_dist_max": 55.0,
        "alt_distinct_fragment_starts": 8,
        "alt_frac_distinct_starts": 1.0,
        "alt_duplicate_reads": 0,
        "alt_secondary_or_supp_reads": 0,
        "normal_depth": 61,
        "normal_alt_count": 0,
        "normal_vaf": 0.0,
        "normal_other_base_count": 0
    }
}

with open("adjudication.json", "w") as fh:
    json.dump({"reasoning_trace": REASONING, "verdict_object": VERDICT}, fh, indent=2)

# merge derived features into evidence.json
ev = json.load(open("evidence.json"))
der = json.load(open("derived_features.json"))
ev["derived_features"] = {
    "method": "custom pysam pass written in the run dir, using the copied (path-fixed) bam_access helper; count_coverage plus a per-read CIGAR walk",
    "tumor_count_coverage": der["tumor"]["count_coverage"],
    "normal_count_coverage": der["normal"]["count_coverage"],
    "tumor_alt_read_NM_hist": der["tumor"]["alt_read_NM_hist"],
    "tumor_ref_read_NM_hist": der["tumor"]["ref_read_NM_hist"],
    "normal_ref_read_NM_hist": der["normal"]["ref_read_NM_hist"],
    "tumor_3prime_flank_base_hist": der["tumor"]["next_base_on_reads"],
    "normal_3prime_flank_base_hist": der["normal"]["next_base_on_reads"],
    "extractor_modifications": "shared extractor and scripts/ untouched; worked from a copy (bam_access_copy.py) with only the data-dir path fixed, plus a custom per-read script"
}
with open("evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("adjudication.json and updated evidence.json written")