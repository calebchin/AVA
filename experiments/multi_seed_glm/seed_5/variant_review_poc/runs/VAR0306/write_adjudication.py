import json

reasoning = """STEP 1 - Ran the shared extractor as instructed on chr15:29835375 G>C.
TUMOR: depth 45, ref 0, alt 45, VAF 1.0. NORMAL: depth 63, ref 63, alt 0, VAF 0.0.

STEP 2 - Tumor alt-read quality screen (from evidence.json per-read table and aggregates):
- Base quality: median 42, mean 39.9, min 22, zero reads below BQ20. Solid.
- Mapping quality: all 45 alt reads exactly MQ 60; MQ0 count 0; no reads below MQ20. No
  multi-mapping/low-confident-mapping signature.
- Strand: 13 forward / 32 reverse. Mild imbalance (29% forward) but both strands carry the
  alt allele in quantity, so this is fragment-level sampling variation, not the one-strand-only
  signature of an oxidative/FFPE or strand-limited mapping artifact.
- Read position: median end-distance 24bp; only 5/45 (11%) within 5bp of a read end, spread
  across many fragments (end distances range 0-65bp). Not an end-clustering (terminal
  misincorporation) pattern.
- Alignment burden: soft-clip burden 0.0 on all reads; NM median 1, max 2 (NM=1 is expected for
  every alt read because the variant base itself is the single mismatch; only a minority have one
  extra mismatch). No misalignment/indel-adjacent signature.
- Fragment support: 38 distinct fragment start positions among 45 alt reads (84%), only 2 PCR
  duplicates, 0 secondary/supplementary. This is independent-molecule support, not a duplicate
  stack inflating the call.

STEP 3 - Normal screen: 63 primary reads, all REF G, 0 alt. Alt allele absent; with 63x depth the
95% upper bound on normal VAF is roughly 3/63 ~ 4.8%, so this is not a shared/germline het (which
would show ~50%) or even a low-level germline signal above ~5%.

STEP 4 - Custom check (my context_check*.py scripts; extractor copy kept as VAR0306_extractor.py,
unmodified): I profiled base composition and NM across a +/-200bp window using bam_access.
- Tumor bases around the locus 29835372-78: T,C,A,[C],C,T,T - homogeneous; normal: T,C,A,[G],C,T,T.
- No OTHER position in either sample within +/-200bp has >=3 non-majority reads. So there is no
  neighboring somatic/germline variant creating an alternate-haplotype context, and no local
  misalignment cluster that would explain ref-allele reads failing to map in the tumor.
- NM distributions in the window are similar between tumor (112/229 reads NM=0) and normal
  (176/265 NM=0): no excess misalignment in the tumor around this locus.
- Initial aligned-pair parsing was order-flipped in my first scripts (pairs return (query, ref) in
  this helper); I detected and corrected this, and verified the exact position: tumor 45/45 C,
  normal 63/63 G at 29835375.

STEP 5 - Integration. Every artifact axis the rubric names is negative: no strand bias to
speak of, high BQ, uniform MQ60, variant mid-read for 89% of reads, zero soft-clipping, low NM,
84% distinct fragments, alt absent in the normal. The one atypical feature is VAF 1.0 in the
tumor (zero of 45 reads show ref). A simple heterozygous clonal SNV would be expected around 50%
VAF, so 45/45 alt implies either loss of the ref allele (copy-neutral LOH or deletion of the ref
haplotype, a bona fide somatic event) or a highly clonal event. Since the normal shows clean 63/63
ref and there is no local sequence context that could induce allele-specific mapping loss of ref
reads in the tumor, a mapping artifact explanation would have to make all ref reads disappear
without leaving low-MQ or soft-clipped traces - which the data flatly contradict. Weighing the
clean, corroborated read evidence against the single unusual VAF feature, I call this a real
somatic SNV, with residual uncertainty reserved for the homozygous/LOH character of the call."""

verdict = {
    "variant_id": "VAR0306",
    "verdict": "real",
    "p_real": 0.85,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt 45/45 reads, VAF 1.0; normal alt 0/63 (essentially absent)",
        "alt on both strands: 13 fwd / 32 rev (29% fwd, no strand-limited artifact)",
        "all 45 alt reads MQ 60, BQ median 42, 0 reads BQ<20, MQ0=0",
        "38/45 distinct fragment starts, only 2 duplicates, 0 secondary/supplementary",
        "+/-200bp scan: no other position with >=3 non-major reads in either sample (no haplotype/misalignment context)"
    ],
    "justification": "IGV view: 45 tumor reads all C, 13 fwd/32 rev, all MQ60, BQ median 42, end-distance median 24bp (11% within 5bp of end), zero soft-clipping, NM median 1 (just the variant), 38/45 distinct fragments vs 2 duplicates; normal is 63/63 ref G. A +/-200bp base-by-base scan I ran shows homogeneous flanks in both samples and no neighboring variant, so no allele-specific mapping trap explains ref-read loss. All named artifact axes are negative. VAF 1.0 (0/45 ref) is the one atypical feature, implying LOH/homozygous clonality rather than a simple het SNV, which tempers confidence; read evidence overall supports a real somatic variant.",
    "key_features": {
        "tumor_depth": 45, "tumor_ref": 0, "tumor_alt": 45, "tumor_vaf": 1.0,
        "normal_depth": 63, "normal_ref": 63, "normal_alt": 0, "normal_vaf": 0.0,
        "alt_strand_fwd_rev": "13/32", "alt_frac_fwd": 0.289,
        "alt_bq_median": 42.0, "alt_bq_min": 22.0, "alt_bq_lt20_count": 0,
        "alt_mapq_median": 60.0, "alt_mapq_min": 60.0, "alt_mapq0_count": 0,
        "alt_end_dist_median_bp": 24.0, "alt_within_5bp_of_end": 5, "alt_frac_within_5bp": 0.111,
        "alt_within_30bp_of_end_frac": 0.667,
        "alt_nm_median": 1.0, "alt_nm_max": 2.0, "alt_softclip_mean": 0.0,
        "alt_distinct_fragment_starts": 38, "alt_frac_distinct_starts": 0.844,
        "alt_duplicate_reads": 2, "alt_secondary_or_supplementary": 0,
        "window_other_nonmajor_positions_ge3reads": 0, "window_bp_scanned": 200
    }
}

with open("adjudication.json", "w") as f:
    json.dump({"reasoning_trace": reasoning, "verdict_object": verdict}, f, indent=2)
print("adjudication.json written")
