import json

reasoning_trace = """STEP 1 - Ran the shared extractor (unmodified) at chr9:85626698 G>C.
TUMOR: depth 58 (primary), ref 16, alt 42, other 0, VAF 0.7241.
NORMAL: depth 68, ref 68, alt 0, VAF 0.0.

STEP 2 - Canonical artifact screens from the extractor.
- Strand: alt 17 fwd / 25 rev (ref 6/10), Fisher SBp=1.0 -> no strand bias.
- Base quality: alt median 42, mean 40.6, min 27, zero alt bases BQ<20 (ref median 42) -> not a low-Q error.
- Mapping: alt MQ uniformly 60 (n=42, no MQ0, none <20) -> not a mis-mapped pileup.
- Read position: only 5/42 alt reads within 5bp of a read end (12%); end-dist spread ~0-74 with median 24.5 -> SNV not end-clustered. 24/42 within 30bp is expected for this read-length geometry, and end_dist values are broadly distributed (0,0,3,3,5,8,9,10,...74), not clumped at one offset.
- Fragment support: 35 distinct fragment starts among 42 alt reads (83%), 0 duplicates, 0 secondary/supplementary, all proper pairs -> alt support is NOT a duplicate stack.
- Soft- clipping: 0 on all 42 alt reads.
- Other bases/deletions at the site: 0 -> pileup is clean G or C only.

STEP 3 - One apparent concern from the extractor: alt NM median 4 (max 5) vs no ref-NM reported.
I wrote custom scripts (copy in my workdir, using bam_access + MD tags) to resolve this:
- Tumor ref reads (n=16): 0 extra mismatches per read (MD median 0).
- Tumor alt reads (n=42): MD shows a shared 3bp DELETION at 85626685-85626687 (10bp upstream of the SNV) on 36/42 alt reads; NM=4 = 3 deletion bases + the SNV itself. Only 3 alt reads have any other SNV-level mismatches (singletons at offsets -39, -10, +83).
- The same 3bp deletion is present in the NORMAL on 31/68 reads (~46%, germline heterozygous), and crucially ALL normal deletion-carrying reads still show G at chr9:85626698 (normal alt = 0/68). If the C were an indel-junction misalignment artifact, normal deletion reads would show it too; they do not.
- The 6 alt reads lacking the deletion all start (85626686..85626697) downstream of the deletion window, so they simply do not span it; haplotype coherence is perfect: 0 tumor reads are G-with-deletion, 36 are C-with-deletion, ~6 are C-not-spanning-deletion.
So the elevated NM is fully explained by a germline 3bp deletion riding on the same haplotype, not by misalignment of the alt reads.

STEP 4 - Biological coherence.
The alt allele sits exclusively on the deletion haplotype (somatic SNV acquired on a germline-deletion haplotype; VAF 0.72 in tumor vs 0 in normal, with the tumor showing an imbalance of the two haplotypes consistent with a somatic copy/haplotype shift). Depth ~58-68 and 35 independent fragments make a false call at VAF 72% essentially implausible.

STEP 5 - Weighing.
Everything points REAL: both strands, BQ 42, MQ 60, spread across read positions, 35 distinct fragments, no dups/clips, and 0/68 normal support. The only mild flags (NM~4, 57% within 30bp of an end) are traced to benign causes above. Residual doubt: none material; the custom control (normal deletion reads remain G) is the strongest single argument.
Verdict: real somatic SNV, p_real 0.95, high confidence."""

verdict_object = {
  "variant_id": "VAR0324",
  "verdict": "real",
  "p_real": 0.95,
  "confidence": "high",
  "decisive_features": [
    "normal alt 0/68 at depth 68 vs tumor VAF 0.7241 (42/58)",
    "alt on both strands 17F/25R, Fisher SBp=1.0",
    "alt BQ median 42 min 27, 0 reads BQ<20",
    "35/42 alt reads from distinct fragment starts, 0 duplicates/secondary/supplementary",
    "custom: 31/68 normal reads carry the shared 3bp del at 85626685 yet all show G at the locus (alt-reads' NM=4 = 3 del bases + SNV)"
  ],
  "justification": "Tumor shows 42/58 reads as C (VAF 0.72) while the matched normal has 0/68 C, so this is not germline or shared signal. Alt support is balanced on both strands (17F/25R, SBp=1.0), with high base quality (median 42, min 27, none <20) and uniform MAPQ 60, no MQ0. Only 5/42 alt reads fall within 5bp of a read end and the alt comes from 35 distinct fragment starts with zero duplicates, secondary or soft-clipped reads. The one flagged feature - alt NM median 4 - resolves benignly: those reads carry a germline 3bp deletion at 85626685 (36/42 alt, also 31/68 normal reads) plus the SNV; every normal deletion-carrying read still reads G here, excluding indel-junction misalignment. Consistent with a clonal somatic SNV on a germline-deletion haplotype.",
  "key_features": {
    "tumor_depth": 58, "tumor_alt": 42, "tumor_ref": 16, "tumor_vaf": 0.7241,
    "normal_depth": 68, "normal_alt": 0, "normal_vaf": 0.0,
    "alt_strand_fwd": 17, "alt_strand_rev": 25, "strand_bias_fisher_p": 1.0,
    "alt_baseq_median": 42, "alt_baseq_min": 27, "alt_baseq_lt20": 0,
    "alt_mapq_median": 60, "alt_mapq0_count": 0,
    "alt_frac_near_end_5bp": 0.119,
    "alt_distinct_fragment_starts": 35, "alt_frac_distinct_starts": 0.833,
    "alt_duplicate_reads": 0, "alt_secondary_or_supp_reads": 0, "alt_softclipped_reads": 0,
    "alt_nm_median": 4, "tumor_ref_mismatches_per_read_median": 0,
    "custom_shared_3bp_del_at_85626685_tumor_alt_reads": 36,
    "custom_same_del_in_normal_reads": 31,
    "custom_normal_deletion_reads_with_G_at_site": 31,
    "custom_c_reads_without_deletion_all_start_downstream": True
  }
}

with open('adjudication.json','w') as f:
    json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object}, f, indent=1)
print('written adjudication.json')
