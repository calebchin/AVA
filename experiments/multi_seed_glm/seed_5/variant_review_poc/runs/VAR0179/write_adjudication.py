import json
reasoning = """STEP-BY-STEP TRACE (blind, read-level only)

1. Ran the shared extractor on chr8:2919712 C>T. Headline: tumor depth 36, ref 34, alt 2 (VAF 0.0556); normal depth 37, ref 37, alt 0. Tumor alt strand 2 fwd / 0 rev (Fisher p=0.105); alt BQ median 19 (11 and 27), alt BQ<20 = 1; alt MQ median 56.5 (53 and 60); alt NM median 2.5; one alt read soft-clipped (6 bp); distinct alt fragment starts 2/2; no duplicates/secondary/supplementary.

2. I wrote a custom copy (VAR0179_extractor.py, my own directory): direct fetch of every read overlapping the site with an exact softclip-aware cigar walk, plus a +/-40 bp pileup that takes the per-column majority base as a pseudo-reference and profiles per-read mismatch burden. Changes vs the shared script: no reference fasta is exposed through bam_access, so majority-vote pseudo-reference; full read-level table; verified each T call per base via get_reference_positions.

3. Verification resolved an ambiguity: a direct fetch briefly suggested a third T-read (20848, cigar 2S51M, reverse, MQ60) but the exact walk shows that read carries C (BQ42) at 2919712 - the apparent T was my off-by-2 softclip offset. Final tumor support: exactly 2 alt reads; normal has 0 (direct fetch confirms).

4. Read-by-read on the 2 alt reads:
   - 9052 (+, 55M, MQ60, BQ27, NM3): within a +/-40 bp window its ONLY discordant base is the variant itself; variant base sits 23 bp from the 5' aligned start / 31 bp from the 3' end. This read is individually credible.
   - 34455 (+, 6S48M, MQ53, BQ11, NM2): the variant base is 17 bp from the 3' read end, 6 bp soft-clip on the 5' end, and the read's 3' region is mismatch-rich (adjacent bases BQ 11, 11, 22 at 2919708-09/2919707). Classic low-quality tail error.

5. Integration. Both alt reads are forward strand while the tumor ref skew is 10 fwd / 24 rev; under a balanced-strand false model P(2/2 fwd) ~ 0.29^2 ~ 0.086, a ~3.5-fold likelihood penalty (Fisher p=0.105, underpowered at n=2 but directional). The local sequence context is T-rich (T T C T T | C | T T T C), exactly where C>T miscalls cluster. One of the two supporting reads carries multiple artifact signatures (BQ11, softclip, near-end, mismatch burden). The second read alone, at BQ27 with no local discordance, from a distinct fragment, with no alt in 37 normal reads, is the only thing arguing for real - and per the instructions, one clean read at this alt count is not sufficient positive evidence: expected C>T miscalls from 34 high-BQ reads are low in absolute terms, but strand agreement with error-prone reads, the T-rich context, and read-end/softclip signatures line up on the artifact side better than any feature argues for real.

6. Verdict: ARTIFACT. The variant is effectively a single-read observation (one junk read + one marginal read), mono-directional in strand, absent from the normal. p_real ~ 0.22, confidence medium (a true ~5.6% VAF subclone can look like this, but the evidence never rises above one credible read against several directional artifact signatures)."""
verdict = {
  "variant_id": "VAR0179",
  "verdict": "artifact",
  "p_real": 0.22,
  "confidence": "medium",
  "decisive_features": [
    "tumor alt=2/36 (VAF 5.6%), both forward strand (2/0) vs ref 10 fwd/24 rev; Fisher p=0.105",
    "one alt read has BQ=11 with 6bp softclip, MQ53, NM2, variant base 17bp from 3' read end",
    "alt reads carry NM 2-3; one is locally mismatch-rich in its 3' region",
    "alt absent in normal: 0/37 reads",
    "second alt read (BQ27, MQ60, 55M) is the only credible support; C>T sits in a T-rich context (TTCTT[C]TTTC)"
  ],
  "justification": "Tumor shows 2/36 alt (5.6% VAF), normal 0/37. Both alt reads are forward strand against a 10-fwd/24-rev ref background (Fisher p=0.105; P(2/2 fwd|balanced)~0.086). One support read is a textbook error: BQ11, 6bp softclip, MQ53, NM2, base 17bp from the read end in a mismatch-rich tail; the other (BQ27, MQ60) is the sole credible read and its C>T sits in a T-rich local context where C>T miscalls concentrate. With only one marginal read and strand/context/read-end signatures aligned on the artifact side, a true 5.6% subclone cannot be distinguished from noise, so I call artifact.",
  "key_features": {
    "tumor_depth": 36, "tumor_alt": 2, "tumor_vaf": 0.0556,
    "normal_depth": 37, "normal_alt": 0,
    "alt_strand_fwd_rev": "2/0", "alt_strand_fisher_p": 0.10476,
    "alt_baseq_median": 19.0, "alt_baseq_min": 11.0, "alt_baseq_lt20": 1,
    "alt_mapq_median": 56.5, "alt_mapq_min": 53.0, "alt_mapq0": 0,
    "alt_nm_median": 2.5, "alt_nm_max": 3.0,
    "alt_softclipped_reads": 1, "alt_softclip_bp": 6,
    "alt_dist_to_read_end_min_bp": 17, "alt_within_5bp_of_end": 0, "alt_within_30bp_of_end": 2,
    "alt_distinct_fragment_starts": 2, "alt_duplicates": 0, "alt_secondary_supp": 0,
    "ref_strand fwd_rev": "10/24", "ref_baseq_median": 42.0,
    "derived_clean_alt_reads": 1, "derived_artifact_signature_reads": 1,
    "derived_context_around_pos": "TTCTT[C]TTTC (T-rich)",
    "derived_third_T_read_resolved_to": "C/BQ42 (ref)"
  }
}
json.dump({"reasoning_trace": reasoning, "verdict_object": verdict},
          open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0179/adjudication.json","w"), indent=2)
print("adjudication.json written")
