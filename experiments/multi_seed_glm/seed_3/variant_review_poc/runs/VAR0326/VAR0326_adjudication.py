import json

reasoning_trace = """Step 1 - Extractor run on chr7:115563236 C>T. TUMOR: depth 172 (180 total, 8
non-primary), ref 171, alt 1, VAF 0.0058. Strand of alt: 1 forward / 0 reverse. Alt base quality 42,
alt MAPQ 60, MQ0 = 0. Alt read sits 49 bp from its read end (never within 30 bp of an end), NM median
2, softclip 0, duplicate 0, secondary/supplementary 0, 1 distinct fragment start, proper pair.
NORMAL: depth 68, alt 0, so the allele is absent from the normal.

Step 2 - Because support is a single read, I re-derived read-level detail with my own scripts
(VAR0326_custom*.py, using bam_access open_tumor/open_normal). I confirmed the pileup is monomorphic
at every base from -60 to +60 around the locus except this one read; the derived consensus is identical
whether or not the 11 duplicate-flagged reads in the window are included. I also confirmed only ONE
read of any flag class carries a T at 115563236 (1/172) and only ONE read, the same one, carries a T at
the adjacent base 115563237 (tumor 1/173, normal 0/72).

Step 3 - Anatomy of the single alt read (K00139:315:HKKFGBBXX:1:1108:29623:35862): 117M, MAPQ 60,
NM = 2. Its only two mismatches vs the pileup consensus are: the variant base T at 115563236 (BQ 42)
and, critically, an extra T at the immediately adjacent base 115563237 (BQ 42), where every other read
in both samples shows C. So the read encodes a CC>TT doublet. A true C>T SNV predicts C at 115563237;
a genuine independent SNV at the adjacent base hitting exactly this same single molecule as well, in a
sample with depth 172 and no other support at either site, is astronomically unlikely. The much
simpler explanation is a clustered substitution error within one read - C>T is the classic
damage/incorporation error signature.

Step 4 - Weighting: the qualities that are usually decisive all look clean here (BQ 42, MQ 60, no
softclip, no duplicate stack, mid-read position, absent in normal, 1 distinct fragment). But all of
that measures only the one read itself and cannot distinguish a genuine low-VAF allele from a
single-molecule error; per the guidance, absence of artifact signatures at very low alt counts is not
positive evidence. Positive-counterside evidence: a co-mismatched adjacent base on the same molecule,
and single-strand-only support, from a single fragment start.

Step 5 - Verdict: the clustered two-base mismatch carried entirely by one molecule is decisive against
a real somatic SNV. Verdict artifact, low-ish confidence because with n=1 I cannot rule out a true
subclonal CC>TT event entirely. p_real = 0.12."""

verdict_object = {
    "variant_id": "VAR0326",
    "verdict": "artifact",
    "p_real": 0.12,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt support is a single read: 1/172, VAF 0.0058, 1 distinct fragment start",
        "same read also carries T at adjacent 115563237 (tumor 1/173, normal 0/72): CC>TT cluster in one molecule",
        "alt read present on forward strand only (1 fwd / 0 rev)",
        "alt allele absent in normal: 0/68",
        "alt read otherwise clean: BQ 42, MAPQ 60, 49 bp from read end, 0 softclip, NM 2"
    ],
    "justification": "The tumor shows exactly one alt molecule (1/172, one fragment start, forward strand only) and the normal has 0/68. The single alt read (MQ 60, BQ 42, 49 bp from end, no softclip) looks clean, but with n=1 that is not evidence of reality. Decisively, its only two mismatches (NM 2) are T at 115563236 and T at the adjacent 115563237 where 172/173 other reads are C - a CC>TT doublet confined to one molecule, which a single real SNV cannot produce and which fits a clustered C>T sequencing/damage error. Judged artifact with residual doubt for a true subclonal CC>TT event.",
    "key_features": {
        "tumor_depth": 172,
        "tumor_alt_reads": 1,
        "tumor_vaf_from_reads": 0.0058,
        "tumor_alt_strand_fwd_rev": "1/0",
        "tumor_alt_distinct_fragment_starts": 1,
        "alt_baseq_median": 42.0,
        "alt_mapq_median": 60.0,
        "alt_distance_to_nearest_read_end": 49,
        "alt_softclip": 0,
        "alt_duplicate_reads": 0,
        "alt_secondary_or_supp": 0,
        "alt_nm_median": 2.0,
        "adjacent_base_mismatch_in_same_alt_read": 1,
        "tumor_T_at_115563237": "1/173 (same read)",
        "normal_depth": 68,
        "normal_alt_reads": 0,
        "locus_pileup_monomorphic_elsewhere": 1,
        "tumor_max_other_reads_mismatches_vs_consensus": 3
    }
}

json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object},
          open("adjudication.json", "w"), indent=2)
print("written adjudication.json; verdict:", verdict_object["verdict"], "p_real:", verdict_object["p_real"])
