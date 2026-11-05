import json
ev = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0173/evidence.json"))
ev["derived_features"] = {
    "method": "VAR0173_extractor.py (modified copy): keyed get_aligned_pairs on reference positions and pulled (a) per-alt-read MD-tag mismatch positions, (b) background NM distribution of ref reads, (c) mismatch hotspot scan across reads spanning the locus, (d) fragment identity (start/strand/tlen/mate) of alt reads. Files: custom_view.json in this run dir.",
    "tumor_ref_nm_counts": {"0": 22, "1": 25, "2": 2},
    "normal_ref_nm_counts": {"0": 20, "1": 19, "4": 1},
    "alt_md_mismatches_per_read": [
        {"read": "…7:1101:9749:41276", "md": "47A34G20", "other_mism": "none within 10bp of locus except shared 131853105 hotspot"},
        {"read": "…7:2113:13910:23415", "md": "10A34G52", "other_mism": "none within 10bp of locus except shared 131853105 hotspot"},
        {"read": "…3:1122:17686:15398", "md": "34G20", "other_mism": "only the locus itself"},
        {"read": "…5:2227:14103:4305", "md": "12G92", "other_mism": "only the locus itself"}
    ],
    "nearby_mismatch_hotspot_1bp": "0-based 131853105 (1-based 131853106): 28/30 spanning tumor reads and 21/21 spanning normal reads mismatch vs stored MD ref base — present in BOTH samples, so background/reference-consistency noise, not specific to alt reads.",
    "alt_reads_distinct_fragments": 4,
    "alt_reads_same_fragment_pairs": 0,
    "alt_non_locus_mismatch_shared_by_all_alt_reads": "none",
    "tumor_alt_vaf": 0.0755,
    "normal_alt_fraction": 0.0,
    "ref_frac_within_25bp_of_end_tumor": 0.633,
    "alt_frac_within_30bp_of_end_tumor": 0.75
}
json.dump(ev, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0173/evidence.json", "w"), indent=1)

adj = {
    "reasoning_trace": (
        "Blind read-level adjudication, VAR0173 chr10:131853141 G>T.\n\n"
        "1. Extractor baseline. Tumor: 53 primary reads, 49 ref, 4 alt-T, 0 other, VAF 0.0755. "
        "Normal: 40 primary reads, 40 ref, 0 alt, VAF 0.0. The locus is otherwise clean: no other base and no indel/skip signal anywhere.\n\n"
        "2. Per-alt-read quality. All 4 alt reads: MAPQ 60 (0 reads below 20, 0 at MQ0), base quality 42 on 3 reads and 32 on the fourth "
        "(no BQ<20), all in proper pairs, 0 duplicates, 0 secondary/supplementary, 0 soft-clipped bases. Strand: 2 forward + 2 reverse; "
        "Fisher strand-bias p = 1.0 — no strand artifact.\n\n"
        "3. Positional spread. End distances of alt bases: 20, 45, 20, 12 bp. None within 5 bp of a read end; 3/4 lie within 30 bp, but this "
        "matches the local read-geometry background (31/49 = 63.3% ref reads also end within 25 bp), so end-proximity is not an artifact flag here. "
        "No clustering into a single fragment: 4 distinct fragment start positions (131853058, 131853095, 131853106, 131853128) from 4 different "
        "lanes (7,7,3,5), all with distinct mates — a duplicate-stack or same-fragment artifact is excluded.\n\n"
        "4. Custom checks (modified extractor copy, see evidence.json derived_features). Background NM: 25/49 tumor ref reads have NM>=1 "
        "(mostly NM=1 from a nearby base whose MD reference base is contradicted by essentially ALL spanning reads in BOTH tumor and normal — "
        "a reference/MD consistency quirk, common background). The 4 alt reads have NM 1-2, i.e. statistically indistinguishable from ref reads "
        "of this region, and their MD strings show no shared secondary mismatch distinctive of alt reads; the only shared other mismatch "
        "(0-based 131853105) fires in 28/30 spanning tumor ref reads and 21/21 spanning normal reads. Soft-clip burden zero on alt reads.\n\n"
        "5. Normal comparison. 0 alt-supporting reads in 40 normal reads at the same locus, with similarly good BQ/MQ — so germline or shared "
        "signal is excluded at the read level (a heterozygous germline would show ~50% VAF; even a mosaic would show fractional support).\n\n"
        "6. Integrated judgement. Every artifact axis (strand bias, base quality, mapping quality, read-end clustering, soft-clipping/misalignment, "
        "duplicate stacking, fragment multiplicity) is negative; all real-somatic axes (bilateral strand support, high BQ, MQ60, multi-fragment "
        "support, absence in the normal) are positive. The main limitation is small numbers: exactly 4 alt reads at VAF 7.5%. Since the prompt "
        "cautions that absence of artifact signatures at low alt counts is weak positive evidence, I temper confidence but not the direction: "
        "the pattern (4 independent fragments, two lanes, both strands, clean MD) is what a genuine subclonal/low-VAF somatic SNV looks like, "
        "and a 4-read coincident error pattern across 4 independent fragments on both strands with 0 normal support is implausible. "
        "Verdict: real somatic SNV, p_real 0.8, medium confidence.\n"
    ),
    "verdict_object": {
        "variant_id": "VAR0173",
        "verdict": "real",
        "p_real": 0.8,
        "confidence": "medium",
        "decisive_features": [
            "4/53 tumor alt reads (VAF 0.0755) vs 0/40 in normal",
            "strand 2 fwd / 2 rev among alt reads; Fisher SB p = 1.0",
            "alt MAPQ 60 on all 4 reads; 0 MQ0; alt BQ median 42, min 32",
            "4 distinct fragment starts among 4 alt reads, 0 duplicates, 0 soft-clipped",
            "alt NM 1-2 vs background 25/49 ref reads with NM>=1"
        ],
        "justification": (
            "Four tumor reads carry T at chr10:131853141 with MAPQ 60, base quality median 42 (min 32), 2 forward and 2 reverse strands "
            "(Fisher p=1.0), no soft-clipped bases, no duplicates/secondaries, and four independent fragment start positions from different "
            "lanes; the closest alt base sits 12 bp from a read end but ref-read end geometry matches (63% of ref reads end within 25 bp). "
            "Alt-read NM (1-2) equals the regional background, and MD tags show no alt-specific neighboring error beyond a hotspot present in "
            "both samples. Normal reads show 0/40 supporting T. Pattern is a clean low-VAF somatic SNV; the only weakness is that 4 reads is "
            "small for statistics, which lowers confidence but not direction."
        ),
        "key_features": {
            "tumor_depth": 53,
            "tumor_alt": 4,
            "tumor_ref": 49,
            "tumor_vaf": 0.0755,
            "tumor_alt_fwd_strand": 2,
            "tumor_alt_rev_strand": 2,
            "strand_bias_fisher_p": 1.0,
            "alt_baseq_median": 42.0,
            "alt_baseq_min": 32.0,
            "alt_mapq_median": 60.0,
            "alt_mapq0_count": 0,
            "alt_min_end_dist": 12.0,
            "alt_within_5bp_of_end": 0,
            "alt_within_30bp_of_end": 3,
            "ref_frac_end_within_25bp": 0.633,
            "alt_nm_median": 1.5,
            "ref_reads_with_nm_ge_1": "25/49",
            "alt_softclip_total": 0,
            "alt_distinct_fragment_starts": 4,
            "alt_duplicate_reads": 0,
            "alt_secondary_or_supp_reads": 0,
            "normal_depth": 40,
            "normal_alt": 0,
            "normal_vaf": 0.0
        }
    }
}
json.dump(adj, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0173/adjudication.json", "w"), indent=1)
print("wrote both files")
