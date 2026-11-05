import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0194/evidence.json"
AD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0194/adjudication.json"

with open(EV) as f:
    ev = json.load(f)

ev["custom_features"] = {
    "alt_read_nm_tag": 5,
    "alt_read_mismatch_offsets_vs_locus": [-2, 0, 6, 7, 10],
    "alt_read_mismatch_observed_bases": ["T", "T", "T", "T", "T"],
    "alt_read_mismatches_all_T": True,
    "alt_read_polyT_context": "MD shows consecutive T run spanning locus (offsets -10..+8 all T per read sequence); alt read aligned inside poly-T tract",
    "tumor_ref_reads_with_T_mismatch_within_10bp_MDtag": 3,
    "tumor_ref_reads_with_any_mismatch_MDtag": 6,
    "normal_ref_reads_with_T_mismatch_within_10bp_MDtag": 1,
    "custom_check": "MD-tag mismatch profiling on all reads covering locus (tumor 37, normal 49); only 1 read supports ALT",
}
with open(EV, "w") as f:
    json.dump(ev, f, indent=2)

verdict = {
    "variant_id": "VAR0194",
    "verdict": "artifact",
    "p_real": 0.03,
    "confidence": "high",
    "decisive_features": [
        "tumor alt_count=1 of 37 (VAF 0.027), same single fragment start",
        "alt read MD/NM=5 mismatches, all T at offsets [-2,0,+6,+7,+10] around the locus",
        "alt read 10bp from read end (within 30bp), BQ27 vs ref-median BQ42",
        "alt read MAPQ40 vs ref-median MAPQ57.5; strand-fwd only",
        "normal 0/49 alt reads; neighboring T-error context (3/37 tumor ref reads with T mismatch <=10bp)",
    ],
    "justification": (
        "Only 1 of 37 tumor reads supports T> ref (VAF 0.027), from one fragment start. That single "
        "read carries 5 mismatches (NM=5), all observed as T, at offsets -2, 0, +6, +7, +10 around the "
        "candidate -- the candidate base sits inside a run of T errors characteristic of a read/alignment "
        "error in poly-T context, not an isolated true substitution. Supporting signs are also weak: read "
        "is 10bp from its end, MAPQ 40 vs ref-median 57.5, alt BQ 27 vs ref-median 42, forward strand only. "
        "Normal shows 0 alt reads in 49, but with one alt read and no corroboration, absence of normal alt "
        "is not evidence of somatic truth; 3/37 tumor ref reads also carry T misincorporations within 10bp. "
        "Verdict: technical artifact (sequencing/mapping error)."
    ),
    "key_features": {
        "tumor_depth": 37,
        "tumor_alt_reads": 1,
        "tumor_vaf": 0.027,
        "tumor_alt_distinct_fragment_starts": 1,
        "tumor_alt_strand_fwd_rev": "1/0",
        "tumor_alt_median_BQ": 27.0,
        "tumor_ref_median_BQ": 42.0,
        "tumor_alt_median_MAPQ": 40.0,
        "tumor_ref_median_MAPQ": 57.5,
        "tumor_alt_read_NM": 5,
        "tumor_alt_read_end_dist_bp": 10,
        "tumor_alt_within_30bp_of_end": 1,
        "tumor_alt_read_T_mism_offsets": [-2, 0, 6, 7, 10],
        "tumor_ref_reads_T_mismatch_le10bp": 3,
        "normal_depth": 49,
        "normal_alt_reads": 0,
        "normal_vaf": 0.0,
    },
}

adj = {
    "reasoning_trace": (
        "STEP 1 -- Ran the shared extractor. TUMOR: depth 37, ref 36, alt 1, VAF 0.027; ALT read on + strand "
        "only, MQ40 (ref median 57.5), BQ27 (ref median 42), end-dist 10bp, within 30bp of read end, NM=5, "
        "no soft clip, 1 distinct fragment start, not duplicated/secondary. NORMAL: depth 49, ref 49, alt 0.\n"
        "STEP 2 -- Custom check (worked in my own copy VAR0194_extra.py / VAR0194_md.py, using the shared "
        "bam_access helper from the scripts dir; no edits to shared files): I profiled actual mismatches via "
        "MD tags on every read covering the locus. The single ALT read has 5 mismatches, all observed as T, "
        "at offsets -2, 0, +6, +7, +10 relative to the candidate: the candidate base is one error inside a "
        "read-local cluster of T misincorporations (read sequence shows a poly-T run spanning the locus). "
        "This is the signature of a homopolymer/misalignment or systematic read error, not an isolated true "
        "SNV -- a genuine heterozygous or subclonal SNV read would typically show 0-1 coincidental other "
        "mismatches and not a same-base cluster centered on the candidate.\n"
        "STEP 3 -- Context error rate: 6/37 tumor reads covering the locus have any mismatch; 3/37 have a "
        "T-mismatch within +/-10bp of the candidate (normal: 2/49 and 1/49). So T errors are elevated in this "
        "local context in tumor reads, consistent with the candidate arising as one more T misincorporation.\n"
        "STEP 4 -- Integration. At 1 alt read there is no way to satisfy the 'real' criteria (both strands, "
        "spread over fragments, clean reads): support is single-read, single-fragment, single-strand, at read "
        "end region, lower MAPQ/BQ than peers, with 5 all-T mismatches on that very read. The normal's 0 alt "
        "reads cannot rescue this -- at this support level normal absence is uninformative (a true VAF 2.7% "
        "subclonal variant would also be barely detectable, but the read-level evidence itself is artifact-typed). "
        "Verdict: artifact. p_real low (0.03), confidence high for artifact on read-level grounds."
    ),
    "verdict_object": verdict,
}

with open(AD, "w") as f:
    json.dump(adj, f, indent=2)

print("wrote evidence.json (with custom_features) and adjudication.json")