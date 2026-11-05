import json, sys

RUN = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0238"

with open(f"{RUN}/evidence.json") as fh:
    ev = json.load(fh)
try:
    with open(f"{RUN}/extra_features.json") as fh:
        extra = json.load(fh)
except FileNotFoundError:
    extra = None

if extra:
    ev["additional_features"] = {
        "what": ("Derived with modified copy of the extractor (VAR0238_extractor.py) via "
                 "extra.py using bam_access.open_tumor/open_normal: ref-read NM baseline "
                 "and BQ control at the site, other-base composition, and a +/-60bp "
                 "neighborhood primary-read base-composition scan (min base quality 13) "
                 "testing for a locally elevated mismatch/misalignment environment."),
        "ref_read_nm_baseline": extra.get("tumor_ref_nm"),
        "ref_read_bq_lt20": extra.get("tumor_ref_bq_lt20"),
        "other_base_composition_tumor": extra.get("tumor_other_bases"),
        "normal_ref_read_nm_baseline": extra.get("normal_ref_nm"),
        "neighborhood_scan_tumor": {k: extra[k] for k in extra if k.startswith("tumor_neighbor")},
        "neighborhood_scan_normal": {k: extra[k] for k in extra if k.startswith("normal_neighbor")},
    }

try:
    with open(f"{RUN}/extra_features2.json") as fh:
        extra2 = json.load(fh)
    ev["additional_features"]["tumor_window_mixed_consensus_sites"] = {
        "desc": ("Tumor-only scan of +/-60bp window for sites with a minority consensus "
                 "component of >=5 reads (context/noise check): variant site 94761506 is "
                 "T=106/C=15/other; any other window positions with a >=5-read minor "
                 "component are listed."),
        "sites": extra2.get("mixed_positions"),
    }
except FileNotFoundError:
    pass

with open(f"{RUN}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated; additional_features present:", extra is not None)

verdict = {
    "variant_id": "VAR0238",
    "verdict": "real",
    "p_real": 0.93,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt=15/depth=122 reads with VAF=0.124, balanced by strand (6 fwd/9 rev, Fisher p=1.0)",
        "alt base quality median=42 min=32 with 0/15 reads BQ<20; alt MAPQ all 60, MQ0=0",
        "all 15 alt reads have NM=1 and softclip=0 (no misalignment burden); 15/15 distinct fragment starts, dup=1",
        "only 1/15 alt reads within 5bp of read end (end_dist median 29, max 64) -- not end-clustered",
        "normal alt=0/54 (VAF 0.0) -- allele absent in matched normal, rejecting germline/shared artifact",
    ],
    "justification": (
        "Tumor shows 15 alt-supporting reads of 122 (VAF 12.4%), spread over both strands "
        "(6/9, Fisher p=1.0) and 15 distinct fragment starts, with no duplicate stack "
        "(dup=1, 0 secondary/supplementary). Every alt base is high quality (BQ median 42, "
        "min 32; none <20) and every alt read maps at MQ 60 with NM=1 and no soft-clips, so "
        "each alt read carries exactly one mismatch -- the variant itself. Position "
        "distribution looks random (median end_dist 29; only 1/15 within 5bp of an end). "
        "Sequencing error at BQ>=32 across 122 reads would produce <0.1 alt reads, so 15 "
        "cannot be error; the matched normal shows 0/54 alt reads, excluding germline and a "
        "shared artifact. Low-VAF somatic profile with no artifact signature: real."
    ),
    "key_features": {
        "tumor_primary_depth": 122,
        "tumor_ref_count": 106,
        "tumor_alt_count": 15,
        "tumor_other_base_count": 1,
        "tumor_vaf_from_reads": 0.124,
        "tumor_alt_strand_fwd": 6,
        "tumor_alt_strand_rev": 9,
        "tumor_strand_bias_fisher_p": 1.0,
        "tumor_alt_baseq_median": 42.0,
        "tumor_alt_baseq_min": 32.0,
        "tumor_alt_baseq_lt20": 0,
        "tumor_alt_mapq_median": 60.0,
        "tumor_alt_mapq0": 0,
        "tumor_alt_nm_median": 1.0,
        "tumor_alt_nm_max": 1.0,
        "tumor_alt_softclipped_reads": 0,
        "tumor_alt_end_dist_median": 29.0,
        "tumor_alt_end_dist_min": 0.0,
        "tumor_alt_within_5bp_of_end": 1,
        "tumor_alt_within_30bp_of_end": 8,
        "tumor_alt_distinct_fragment_starts": 15,
        "tumor_alt_duplicate_reads": 1,
        "tumor_alt_secondary_or_supp": 0,
        "normal_primary_depth": 54,
        "normal_ref_count": 54,
        "normal_alt_count": 0,
        "normal_vaf_from_reads": 0.0,
    },
}

with open(f"{RUN}/trace_notes.md") as fh:
    trace = fh.read()

with open(f"{RUN}/adjudication.json", "w") as fh:
    json.dump({"reasoning_trace": trace, "verdict_object": verdict}, fh, indent=2)
print("adjudication.json written")