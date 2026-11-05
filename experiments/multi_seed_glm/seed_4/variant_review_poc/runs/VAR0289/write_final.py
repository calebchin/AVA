import json

trace = """STEP 1 - Pileup counts. Tumor chr7:130174400 G>A: depth 94, ref 86, alt 8, no other bases, VAF = 8/94 = 0.0851. Normal: depth 51 with alt 0 (VAF 0.0), so the tumor/normal contrast is 8 vs 0.

STEP 2 - Germline check. With normal depth 51, a germline/germline-contaminating het would be expected to contribute ~25 alt reads; instead normal shows 0/51. A shared (germline) origin is therefore not supported, though a stochastically rare normal read at VAF 0.085 is expected to appear ~4 times in 51 reads and shows zero - consistent with tumor-specific.

STEP 3 - Strand. Alt reads split 3 forward / 5 reverse; Fisher strand-bias p = 1.0. Ref reads also balanced (37F/49R). No strand skew. This is not the single-strand signature of an oxidant/FFPE or mapping-strand bias artifact.

STEP 4 - Base quality. Alt base quality: median 42, min 37 (mean 40.1), 0 reads below Q20. Ref base quality median 42. The alt bases carry the same quality as ref bases; this is not a low-quality phred call.

STEP 5 - Mapping quality. All 8 alt reads have MAPQ 60 (min = median = max = 60); 0 MQ0, 0 below 20 across the 94-read site. Ref reads are also all MAPQ 60. No low-mappability/ambiguous-region signature.

STEP 6 - End clustering. Alt reads' distance to nearest read end: 4, 5, 11, 12, 15, 16, 24, 36 (median 13.5). 2/8 within 5bp of an end (frac_near_end = 0.25), 7/8 within 30bp (frac_near_end_30 = 0.875). The 30bp window is broad and typical of a ~137bp aligned read's base positions; the tight-5bp end count of 2/8 is only mildly elevated, and the distribution is not clustered at a single end or a single template (one read at +5, one at -4, rest mid-read). Not a clear misalignment-at-ends pattern.

STEP 7 - Mismatch/softclip burden. NM tags on alt reads: median 1, min 1, max 2. The variant itself accounts for NM=1, so 7/8 alt reads have no additional mismatch at all and 1 read carries at most one extra. No soft-clipping on any alt read (mean softclip 0). No del/skip at the site. Reads align cleanly, so this is not a misalignment-driven artifact.

STEP 8 - Fragment / duplicate structure. All 8 alt reads come from 8 distinct fragment start positions (frac_distinct_starts = 1.0); 0 duplicates, 0 secondary, 0 supplementary; 8/8 proper pairs. The 8 fragments are spread across read starts 130174313..130174395 and appear on ~4 distinct tiles/lanes, not one tile stack. This is not a PCR-duplicate or tile-failure artifact.

STEP 9 - Mate reads (custom check). I queried each alt read's mate position using a working-dir copy of the extractor's bam_access helper (custom_check.py / mate_check.py). No mate covers the locus (inserts ~330-520bp, mates land beyond the position), so no mate-level corroboration but also no mate-level contradiction. Note: reference sequence was not retrievable through the helper (all N), so I could not directly re-derive alt-read-other-mismatch positions from the reference; I relied on the NM tag instead.

STEP 10 - Integration. The variant has: moderate alt count (8) with 8/8 unique fragments, balanced strands, Q37-42 alt bases at MAPQ 60, clean alignments (NM=1, no soft-clip), zero other bases, and complete absence from the normal at depth 51. The only mild negative is 2/8 alt reads within 5bp of a read end; that alone at 8 reads is weak evidence and does not dominate. Everything else is what a real low-VAF (subclonal, ~8.5%) somatic SNV looks like in a 94x tumor with 101x-depth 51 normal. Verdict: real somatic SNV. Confidence limited by the modest alt count (8 reads) - hence p_real 0.85, confidence medium."""

verdict_object = {
    "variant_id": "VAR0289",
    "verdict": "real",
    "p_real": 0.85,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt 8/94 (VAF 0.0851) vs normal 0/51",
        "alt strand split 3F/5R, strand-bias Fisher p = 1.0",
        "all 8 alt reads MAPQ 60 (0 MQ0); alt BQ median 42, min 37",
        "8/8 alt reads from distinct fragment starts; 0 duplicates, 0 softclipped",
        "alt-read NM median 1 (variant is the only mismatch on 7/8 reads); only 2/8 alt reads within 5bp of a read end"
    ],
    "justification": "Tumor shows 8/94 alt reads (VAF 0.0851) at G>A, all with MAPQ 60, alt base qualities 37-42 (median 42), and balanced 3 fwd/5 rev strand support (Fisher p = 1.0). The 8 alt reads come from 8 distinct fragment starts with 0 duplicates and 0 soft-clips, and NM median 1 means the variant is the only mismatch on 7/8 alt reads, ruling out misalignment. The matched normal has 0/51 alt reads, excluding a germline origin (a would-be het would show ~25 reads there). The only weakness is 2/8 alt reads within 5bp of a read end, which is mild at this alt count. The overall profile matches a genuine low-VAF somatic SNV rather than a sequencing/mapping artifact.",
    "key_features": {
        "tumor_depth": 94,
        "tumor_alt_count": 8,
        "tumor_vaf": 0.0851,
        "normal_depth": 51,
        "normal_alt_count": 0,
        "strand_bias_fisher_p": 1.0,
        "alt_strand_fwd": 3,
        "alt_strand_rev": 5,
        "alt_baseq_median": 42.0,
        "alt_baseq_min": 37.0,
        "alt_mapq_median": 60.0,
        "alt_near_end_5bp": 2,
        "alt_near_end_frac_5bp": 0.25,
        "alt_near_end_frac_30bp": 0.875,
        "alt_nm_median": 1.0,
        "alt_nm_max": 2.0,
        "alt_softclip_mean": 0.0,
        "alt_distinct_fragment_starts": 8,
        "alt_duplicates": 0,
        "alt_secondary_or_supp": 0,
        "ref_strand_fwd": 37,
        "ref_strand_rev": 49
    }
}

out = {"reasoning_trace": trace, "verdict_object": verdict_object}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0289/adjudication.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("adjudication.json written")
