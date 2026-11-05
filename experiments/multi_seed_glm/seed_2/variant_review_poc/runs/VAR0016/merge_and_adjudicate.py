import json, os
d = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0016"
ev = json.load(open(os.path.join(d, "evidence.json")))
try:
    custom = json.load(open(os.path.join(d, "custom_checks.json")))
except Exception:
    custom = None
if custom:
    ev["custom_checks_VAR0016_extractor.py"] = {
        "description": "Off-target mismatch scan (+/-60bp column-consensus) and 7bp context; computed by local modified extractor copy (unmodified shared script NOT touched)",
        **custom
    }
    for s in ("tumor", "normal"):
        c = custom.get(s, {})
        if "n_alt" in c:
            ev[s]["custom_offtarget_alt_clean_reads"] = c["alt_off_mismatch_hist"].get("0", 0)
            ev[s]["custom_offtarget_ref_clean_reads"] = c["ref_off_mismatch_hist"].get("0", 0)
        if "context_consensus_121bp" in c:
            ev[s]["custom_context_p0_minus3_plus3"] = c["context_consensus_121bp"]
json.dump(ev, open(os.path.join(d, "evidence.json"), "w"), indent=2)

verdict_object = {
  "variant_id": "VAR0016",
  "verdict": "real",
  "p_real": 0.93,
  "confidence": "high",
  "decisive_features": [
    "tumor alt=23/150 reads, VAF 15.3%; normal alt=0/57 (VAF 0% vs 5.3% binomial 95% upper bound, below tumor VAF)",
    "alt supported on both strands: 16 fwd / 7 rev (Fisher SB p=0.074, not significant)",
    "all 23 alt reads MQ=60 and alt BQ median 42 / min 32; 0 alt BQ<20, 0 MQ0",
    "alt base spread across read positions: median end-dist 33 bp, only 1/23 (4.3%) within 5 bp of a read end",
    "22/23 alt reads from distinct fragment starts and 22/23 with zero off-target mismatches in a +/-60bp consensus scan; 0 soft-clipped"
  ],
  "justification": "Tumor shows 23/150 alt reads (VAF 15.3%) vs normal 0/57 (VAF 0%, 95% binomial upper bound 5.3%, well below the tumor VAF), arguing somatic rather than germline. Alt reads behave like ref reads: MAPQ 60 on all 23, BQ median 42 (min 32, none <20), zero soft-clips, NM median 1 (max 3), support on both strands 16 fwd/7 rev (Fisher p=0.074, not significant), median distance from read end 33 bp with only 1/23 within 5 bp. 22/23 alt reads come from distinct fragment starts (1 duplicate) and 22/23 carry zero off-target mismatches in a +/-60 bp consensus scan, ruling out a duplicate stack or systematic misalignment. Only 2 ref reads show C>T elsewhere. Evidence is consistent and unambiguous; a real heterozygous/hypoclonal somatic SNV.",
  "key_features": {
    "tumor_depth": 150,
    "tumor_alt_count": 23,
    "tumor_vaf": 0.1533,
    "normal_depth": 57,
    "normal_alt_count": 0,
    "normal_vaf": 0.0,
    "alt_strand_fwd": 16,
    "alt_strand_rev": 7,
    "strand_bias_fisher_p": 0.0741,
    "alt_baseq_median": 42.0,
    "alt_baseq_min": 32.0,
    "alt_baseq_lt20": 0,
    "alt_mapq_median": 60.0,
    "alt_mapq_min": 60.0,
    "alt_mapq0_count": 0,
    "alt_within_5bp_of_end": 1,
    "alt_frac_near_end": 0.043,
    "alt_nm_median": 1.0,
    "alt_nm_max": 3.0,
    "alt_softclipped_reads": 0,
    "alt_distinct_fragment_starts": 22,
    "alt_frac_distinct_starts": 0.957,
    "alt_duplicate_reads": 1,
    "alt_secondary_or_supp_reads": 0,
    "custom_alt_reads_zero_offtarget_mismatches": 22,
    "custom_offtarget_mismatch_hotspots_on_alt": 0,
    "custom_context_p0": "C"
  }
}

reasoning_trace = (
 "Blind read-level adjudication of chr5:5822795 C>T from tumor/normal short-read pileups only "
 "(no caller output, VCF, labels, annotations, web, or databases consulted).\n\n"
 "Step 1 - Ran the provided extractor exactly as specified; it wrote the structured report to "
 "evidence.json (tumor depth 150, ref 127, alt 23, VAF 15.3%; normal depth 57, ref 57, alt 0).\n\n"
 "Step 2 - Wrote my own modified extractor copy, VAR0016_extractor.py, to ask two questions the "
 "provided report does not: (a) do alt reads share an off-target mismatch position with a local "
 "column consensus (a sign of systematic misalignment rather than a true variant), and (b) is the "
 "reference base at the locus actually C on the consensus (guarding against a strand/coordinate "
 "mix-up). What I changed vs the shared script: replaced the per-site feature battery with a "
 "-60..+60 bp window in which I build a per-position consensus over all overlapping reads, then "
 "count, per alt-read and per ref-read, mismatches against that consensus at off-target positions; "
 "I also extract the 7 bp context p0-3..p0+3. Output saved as custom_checks.json and merged into "
 "evidence.json under custom_checks_VAR0016_extractor.py. Only these files in my run directory were "
 "written; the shared venv/ and scripts/ were invoked read-only and not modified.\n\n"
 "Step 3 - Artifact checks, tumor: strand balance 16 fwd / 7 rev among alt reads with Fisher "
 "strand-bias p = 0.074 - no significant strand bias; alt BQ median 42, min 32, none < 20; alt MAPQ "
 "60 for all 23 reads, 0 at MQ0, none < 20; alt base sits a median 33 bp from a read end (mean 34.5, "
 "min 3, max 67), only 1 of 23 (4.3%) within 5 bp and only 39.1% within 30 bp - no end-clustering; "
 "zero soft-clipped alt reads; NM median 1, max 3; proper pairs all 23; 1 duplicate only, 0 "
 "secondary/supplementary; 22 of 23 alt reads come from distinct fragment starts (95.7%), so this is "
 "not a duplicate stack.\n\n"
 "Step 4 - Custom misalignment scan: 22 of 23 alt reads carry ZERO off-target mismatches against the "
 "local consensus in the +/-60 bp window (1 read has 2); ref reads likewise mostly clean (121/127 zero), "
 "and there is no shared off-target hotspot among alt reads - off-target counts are scattered singletons "
 "that also appear in ref reads. So the C>T calls are not explained by a nearby real variant read-through "
 "or systematic misalignment. Consensus at the locus is C (context TTA-CCC-A), confirming the locus is "
 "indeed reference C, and the alt T is a single-base substitution at a mid-read position.\n\n"
 "Step 5 - Normal comparison: 0 alt reads of 57, VAF 0%, while the tumor VAF is 15.3%. A binomial 95% "
 "upper bound on a 0/57 observation is about 5.3%, comfortably below the tumor fraction; the normal "
 "reads there are high quality (ref MAPQ 60, ref BQ median 42), so absence of alt is unlikely to be a "
 "coverage artifact. Ref base quality in the tumor is similar to alt (median 42) and the tumor calls no "
 "other non-ref base at the site (0 other bases), consistent with one clean substitution.\n\n"
 "Step 6 - Integration: every quality, mapping, strand, position and fragmentation axis behaves like the "
 "high-quality reference reads at the same locus, the allele is absent in a well-covered normal, and the "
 "custom scan shows no shared off-target mismatch signature. Known single-feature warnings (modest 16/7 "
 "strand skew with p = 0.074; one read 3 bp from a read end; one read with 2 off-mismatches) are marginal "
 "and fully counterbalanced by the breadth of supporting evidence. The low-alt-count caveat applies in "
 "principle, but at 23 alt reads across 22 independent fragments the artifact-likelihood is very low.\n\n"
 "Conclusion: REAL somatic SNV, p_real = 0.93, confidence high. Files written in the run directory: "
 "evidence.json (extractor + custom features) and adjudication.json (this trace and verdict)."
)
json.dump({"reasoning_trace": reasoning_trace,
           "verdict_object": verdict_object},
          open(os.path.join(d, "adjudication.json"), "w"), indent=2)
print("merged + adjudication written")
