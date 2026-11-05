#!/usr/bin/env python
"""Merge extractor evidence + derived extra features into evidence.json, then
write adjudication.json for VAR0303."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0303"

with open(f"{BASE}/evidence.json") as fh:
    ev = json.load(fh)
with open(f"{BASE}/evidence_extra_VAR0303.json") as fh:
    extra = json.load(fh)

ev["derived_features"] = {
    "note": "Custom probe VAR0303_extractor.py (my modified copy): QNAME-level fragment grouping, "
            "full CIGAR + read-pair fields per alt read, and a +/-60bp window scan of non-reference "
            "base / indel counts per position to establish local background error rate.",
    "tumor_alt_qnames_distinct": extra["tumor"]["distinct_qnames"],
    "tumor_alt_fragment_family_sizes": extra["tumor"]["qname_family_sizes"],
    "tumor_alt_reads_detail": extra["tumor"]["alt_detail"],
    "normal_alt_read_detail": extra["normal"]["alt_detail"],
    "window_scan_tumor_possibly_error_positions": {
        str(w["pos"]): {k: w[k] for k in ("A","C","G","T","ins","del")}
        for w in extra["tumor"]["window"]},
    "window_scan_normal": {
        str(w["pos"]): {k: w[k] for k in ("A","C","G","T","ins","del")}
        for w in extra["normal"]["window"]},
    "interpretation": {
        "tumor_alt_reads_with_alt_at_read_terminal_base(dist<=1)": 2,
        "tumor_alt_reads_mapq_lt20": 2,
        "tumor_alt_reads_all_NM_ge1": True,
        "tumor_credible_alt_reads": 2,
        "normal_alt_read_mapq": 8,
        "shared_lowMQ_fragment_start_tumor_normal": 149979082,
        "local_background_nonref_reads_per_position_tumor": "1-2 of ~170-200",
    },
}
with open(f"{BASE}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)

adj = {
    "reasoning_trace": (
        "Step 1 -- Baseline pileup (extractor): tumor depth 177, ref 170, alt 7 (VAF 3.95%); "
        "normal depth 80, ref 79, alt 1 (VAF 1.25%). Nominal tumor VAF is ~4%, which at first "
        "glance is an excess over the normal, so I examined each alt read individually. "
        "\n\nStep 2 -- Per-read anatomy of the 7 tumor alt reads (QNAME-level, from my modified "
        "extractor): (a) read ...30341 and read ...2951 carry the alt at query positions 149/150 "
        "and 145/147, i.e. the alt base is the second-to-last/last base of the read (end_dist 0 "
        "and 1) with NM=1 -- the classic terminal-base sequencing-error signature; both are on "
        "the reverse strand. (b) read ...37426 has MAPQ 8 and read ...10388 has MAPQ 3 -- "
        "multimapping/misaligned reads vs ref reads at MAPQ 60 median; the MAPQ-8 read starts at "
        "149979082 and the normal's single alt read is ALSO a MAPQ-8 read starting at exactly "
        "149979082 spanning nearly the same 126-128bp insert -- the same misaligning fragment "
        "type appears in both samples, strongly implying a locus/fragment misplacement artifact, "
        "not a somatic allele. (c) read ...23309 has MAPQ 60 but BQ 22 and NM=5 (five mismatches "
        "on one read) -- a generally divergent/misaligned read. (d) Only two reads are credible-"
        "quality: ...33348 (MAPQ 27, end_dist 18, NM 2) and ...31748 (MAPQ 40, end_dist 32, NM 2 "
        "with a 1bp deletion elsewhere in its CIGAR). That is ~2/177 = 1.1% credible VAF, "
        "overlapping the normal's error-level 1.25%. Every one of the 7 alt reads has NM>=1, i.e. "
        "all are imperfectly aligned reads. \n\nStep 3 -- Strand and background: alt is 2 fwd/5 "
        "rev while ref is 102/68 (55%/40%) -- reverse-skewed, Fisher p=0.126 (individually non-"
        "significant but directionally artifact-like, given fwd-strand support is one MAPQ-27 "
        "read and one NM=5/BQ22 read). A +/-60bp window scan shows the local background is 1-2 "
        "non-reference reads per ~175-depth position (many positions): the 7 reads at this "
        "position are a ~3-7x excess, but ~5 of them carry artifact signatures, so the excess "
        "dissolves once read quality is considered. The window also shows scattered singleton "
        "errors and a 2-read low-frequency 1bp indel ~30bp away, i.e. a noisy locus. No alt "
        "reads at 30bp-of-end threshold: 6/7 are within 30bp of an end. No duplicates, no "
        "secondary/supplementary, alt BQ median 37 -- these are the only genuine 'real-like' "
        "features, and 7 independent fragments (distinct QNAMEs) does not rescue the read-"
        "quality breakdown. \n\nStep 4 -- Normal: exactly 1/80 alt read, and it is a MAPQ-8, "
        "reverse, 149979082-start read -- consistent with the same misalignment artifact family, "
        "not with a shared germline allele (a true germline het would give ~40/80). \n\nStep 5 -- "
        "Integration: a real ~4% subclonal SNV would show most support from cleanly aligned "
        "reads; here 5/7 reads are terminal-base errors, multimappers, or degraded reads, "
        "credible support is ~2 reads (~1.1%), and the same low-MAPQ fragment signature recurs "
        "across tumor and normal. I judge this a technical artifact with residual uncertainty "
        "because the two credible reads are on opposite strands and BQ-median is 37, so I set "
        "p_real=0.12, confidence medium."
    ),
    "verdict_object": {
        "variant_id": "VAR0303",
        "verdict": "artifact",
        "p_real": 0.12,
        "confidence": "medium",
        "decisive_features": [
            "2/7 tumor alt reads place the alt base at read-terminal distance 0 and 1 (qpos 149/150, 145/147) with NM=1",
            "2/7 tumor alt reads have MAPQ 3 and 8 vs ref-median MAPQ 60",
            "credible-quality alt reads only 2/7 (MAPQ 27/40, no other defect) -> ~1.1% credible VAF at depth 177",
            "normal's 1 alt read is MAPQ 8 starting at 149979082 -- same low-MQ fragment signature as a tumor alt read",
            "alt strand split 2 fwd/5 rev vs ref 102/68 -- reverse-skewed (Fisher p=0.126)",
        ],
        "justification":
            "Tumor shows 7/177 (3.95%) alt vs normal 1/80, but per-read anatomy kills it: 2 alt "
            "reads carry C at the very last bases of the read (end_dist 0 and 1, terminal-error "
            "pattern), 2 have MAPQ 3 and 8, one has BQ 22 with 5 mismatches, and the lone normal "
            "alt read is again a MAPQ-8 read starting at 149979082 -- the same misaligning-"
            "fragment signature as a tumor alt read, recurring across samples. Only 2/7 reads "
            "(MAPQ 27 and 40, NM 2) look trustworthy, giving ~1.1% credible VAF within the "
            "normal's error rate (1.25%). Alt reads are also reverse-skewed (2/5) vs ref (102/68) "
            "and all have NM>=1. With 6/7 alt reads within 30bp of an end, I call artifact; the "
            "two clean opposite-strand reads keep p_real at 0.12.",
        "key_features": {
            "tumor_depth": 177, "tumor_alt": 7, "tumor_ref": 170, "tumor_vaf": 0.0395,
            "normal_depth": 80, "normal_alt": 1, "normal_vaf": 0.0125,
            "tumor_alt_strand_fwd_rev": "2/5", "tumor_ref_strand_fwd_rev": "102/68",
            "tumor_strand_bias_fisher_p": 0.12638,
            "tumor_alt_bq_median": 37.0, "tumor_alt_bq_min": 22.0, "tumor_alt_bq_lt20": 0,
            "tumor_alt_mapq_median": 39.0, "tumor_alt_mapq_lt20": 2, "tumor_alt_mapq0": 0,
            "tumor_ref_mapq_median": 60.0,
            "tumor_alt_reads_with_end_dist_le1": 2, "tumor_alt_within_5bp_of_end": 2,
            "tumor_alt_within_30bp_of_end": 6,
            "tumor_alt_nm_median": 2.0, "tumor_alt_nm_max": 5.0, "tumor_alt_nm_min": 1.0,
            "tumor_alt_softclipped_reads": 0, "tumor_alt_distinct_fragments": 7,
            "tumor_alt_duplicates": 0, "tumor_alt_secondary_or_supp": 0,
            "tumor_credible_alt_reads_mapq27_and_40_end_dist_18_32": 2,
            "tumor_credible_vaf": 0.011,
            "normal_alt_read_mapq": 8, "normal_alt_read_start": 149979082,
            "shared_lowMQ_fragment_start_tumor_and_normal": 149979082,
            "local_background_nonref_per_position_tumor": "1-2 of ~170-200",
        },
    },
}
with open(f"{BASE}/adjudication.json", "w") as fh:
    json.dump(adj, fh, indent=2)
print("wrote evidence.json (merged) and adjudication.json")