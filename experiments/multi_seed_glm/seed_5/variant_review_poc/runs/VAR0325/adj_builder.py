import json

verdict_object = {
    "variant_id": "VAR0325",
    "verdict": "real",
    "p_real": 0.93,
    "confidence": "high",
    "decisive_features": [
        "tumor 32/32 alt reads, 0 ref, all MQ 60",
        "alt absent in normal (0/63 ref-only reads)",
        "alt on both strands 13 fwd / 19 rev",
        "26/32 distinct fragment starts; 0 duplicates",
        "alt BQ median 42 (min 32); NM median 1, softclip 0"
    ],
    "justification": "Tumor pileup is unanimous for A: 32/32 alt, 0 ref at VAF 1.0, with perfect MAPQ 60 on all 32 alt reads and base qualities median 42 (min 32, none <20). Support is balanced across strands (13 fwd / 19 rev) and comes from 26 distinct fragment starts with zero flagged duplicates and zero secondary/supplementary reads. Mismatch burden is minimal (NM median 1, max 2 — i.e. the variant base is essentially the only mismatch per read) with no soft-clipping and no del/skip. The matched normal is clean: 63/63 ref, 0 alt, so this is not germline or shared signal. End-distance metrics look low only because reads here are short (~50-150 bp); only 3/32 alt reads lie within 5 bp of a read end. No artifact signature is present. The sole caveat is clonal VAF 1.0 in tumor, consistent with a high-purity/LOH event rather than misalignment.",
    "key_features": {
        "tumor_depth": 32,
        "tumor_ref_count": 0,
        "tumor_alt_count": 32,
        "tumor_vaf": 1.0,
        "tumor_alt_strand_fwd": 13,
        "tumor_alt_strand_rev": 19,
        "tumor_alt_bq_median": 42.0,
        "tumor_alt_bq_min": 32.0,
        "tumor_alt_bq_lt20": 0,
        "tumor_alt_mapq_median": 60.0,
        "tumor_alt_mapq0": 0,
        "tumor_alt_within_5bp_of_end": 3,
        "tumor_alt_distinct_fragment_starts": 26,
        "tumor_alt_nm_median": 1.0,
        "tumor_alt_nm_max": 2.0,
        "tumor_alt_softclip_mean": 0.0,
        "tumor_alt_duplicate_reads": 0,
        "tumor_alt_secondary_or_supp": 0,
        "normal_depth": 63,
        "normal_ref_count": 63,
        "normal_alt_count": 0,
        "normal_vaf": 0.0
    }
}

reasoning = (
    "1. Ran the shared extractor for VAR0325 chr18:136334 G>A; evidence.json written to my run dir.\n"
    "2. TUMOR pileup: depth 32, ref=0, alt=32, other=0, del/skip=0 -> VAF 1.0. The tumor looks "
    "homozygous/clonal for A at this site (compatible with a clonal somatic SNV, e.g. with LOH, or a "
    "high-purity sample). Zero ref reads is unusual for a heterogeneous tumor, so I treated it as the "
    "main residual doubt.\n"
    "3. Mapping quality: all 32 tumor alt reads MAPQ 60 (min 60, none MQ0 or <20). A mapping artifact or "
    "repeat-mediated misalignment would show degraded MAPQ; here it is uniformly perfect.\n"
    "4. Base quality: alt BQ median 42, min 32, mean 41.1, none <20. Sequencing-error-driven artifacts "
    "are typically low-BQ; this is high-confidence basecalling.\n"
    "5. Strand: 13 forward / 19 reverse alt reads. No strand bias (extractor reports no significant SB p). "
    "Context-free errors (oxidation, index hopping) typically pile on one strand; this does not.\n"
    "6. Read position: alt_within_5bp_of_end = 3/32 (9.4%); median end-distance 18.5 bp. I custom-checked "
    "read lengths via bam_access (my copy VAR0325_context.py): reads at this site are 53-151 bp with peak "
    "mass around 60-100 bp, so a median nearest-end distance of ~18 bp is exactly what random fragment "
    "starts over short reads give; this is NOT end-clustering.\n"
    "7. Misalignment burden: NM median 1, max 2 across all 32 alt reads (mean 1.09) - the alt base is "
    "essentially the only mismatch each read carries; 0 soft-clipped bases, 0 deletions/skips at the site. "
    "NM min 1 is precisely the expectation for reads truly carrying a single substitution.\n"
    "8. Molecular support: 26/32 distinct fragment start positions, 0 duplicate-flagged reads, 0 "
    "secondary/supplementary, 32/32 proper pairs -> independent molecules, not a PCR/stack artifact.\n"
    "9. NORMAL: 63 reads, 63 ref, 0 alt (VAF 0), ref BQ median 42, MAPQ 60, 32 fwd / 31 rev. The alt allele "
    "is completely absent in the matched normal, ruling out germline and shared/contaminant signal, and the "
    "normal's clean ref pileup confirms the locus itself is well-behaved (no local reference/mapping problem).\n"
    "10. Context check: I opened both BAMs directly with a small custom script (copy of the helper usage, "
    "written only in my run dir) to read lengths and confirm read counts; no other reads at the site are "
    "excluded or anomalous.\n"
    "11. Integration: every artifact axis (strand bias, low BQ, low/zero MQ, end clustering, soft-clip/NM "
    "burden, duplicate stacks) is clean; the normal is negative. The one atypical feature is tumor VAF 1.0 "
    "with 0 ref reads, which is compatible with a clonal somatic SNV (or LOH) and has no technical "
    "explanation in this pileup. Hence REAL somatic with p_real 0.93, high confidence."
)

doc = {"reasoning_trace": reasoning, "verdict_object": verdict_object}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0325/adjudication.json", "w") as fh:
    json.dump(doc, fh, indent=2)
print("written")
