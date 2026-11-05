"""VAR0249: merge derived features into evidence.json and write adjudication.json."""
import json

WD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0249"

with open(WD + "/evidence.json") as f:
    ev = json.load(f)
with open(WD + "/custom_view.json") as f:
    cust = json.load(f)

t = ev["tumor"]
der = {
    "script_changes": "Copied approach into VAR0249_custom_view.py / VAR0249_enddist.py / "
                      "VAR0249_consensus.py in workdir (not modifying shared script). Derived: "
                      "alt-read read-length/offset/cigar detail, neighborhood base composition, "
                      "end-distance distribution of ref vs alt reads, mismatch-vs-consensus rate "
                      "by distance-to-sequencing-3'-end over a 25bp window, per-read tail BQ.",
    "tumor_alt_reads": cust["tumor"]["detail"],
    "normal_alt_reads": cust["normal"]["detail"],
    "tumor_ref_off_end_le8": "17/71 (0.24)",
    "tumor_alt_off_end_le8": "5/5",
    "tumor_alt_d3_list_fwd": [0, 1, 6, 6],
    "tumor_alt_reverse_read_cycle_offset": "variant 8bp from reverse read's sequencing-5' end, cycle ~8/60",
    "mismatch_rate_by_d3_tumor": "0/1/0/0/0/0/2(+2 alt)/0/0/0/0/0/0 for d3 0..12 where d3=0,1,6 'wrong G' cells ARE the candidate alt reads; all other cells 0 mismatches",
    "mismatch_rate_by_d3_normal": "0 mismatches in all d3 buckets 0..12",
    "tumor_ref_nm_dist": "NM=0:66/71; alt reads NM=1 (variant only), reverse alt read NM=2",
    "normal_ref_nm_dist": "NM=0:40/42",
    "alt_fragment_ids": "5 distinct reads, distinct tiles/lanes (7:1222, 1:2126, 1:1107, 1:1210, 3:1105)",
}
ev["derived_features"] = der
with open(WD + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=1)

verdict = {
    "variant_id": "VAR0249",
    "verdict": "real",
    "p_real": 0.75,
    "confidence": "medium",
    "decisive_features": [
        "tumor alt 5/76 (VAF 0.066), BQ median 37, min 32; 0 alt reads with BQ<20",
        "4/5 alt reads MAPQ 60 with NM=1 (variant is the only mismatch); no softclips, 0 duplicates",
        "5/5 alt reads from distinct fragment starts on 5 different tiles",
        "alt essentially absent in normal: 1/43 read, which sits on the final cycle (off_end=0) with NM=2 - error-like, not germline",
        "end-clustering caveat: 5/5 alt reads within 8bp of a read end vs 24% (17/71) of ref reads",
    ],
    "justification": (
        "Tumor shows 5 G reads at 76x (VAF 0.066) with high base quality (median 37, min 32), "
        "4/5 at MAPQ 60 with NM=1 so the variant is the sole mismatch, no softclips or duplicates, "
        "and 5 distinct fragment starts on 5 tiles - not a duplicate or mapping stack. The normal "
        "carries 1/43 G read that sits exactly on the final cycle (off_end=0, NM=2, BQ 32) - an error-like "
        "read, not germline support. Strand split 4F/1R is not significant (Fisher p=0.36). Custom analysis "
        "found no systematic last-cycle error mechanism: mismatch-vs-consensus rate is 0 at every "
        "distance-to-3'-end bucket 0-12 across a 25bp window in both samples, and neighboring ref bases "
        "hold BQ 42 to the last cycle, so the observed end-clustering (5/5 vs 24% baseline, ~8e-4) is most "
        "plausibly coincidence despite being the weakest feature."
    ),
    "key_features": {
        "tumor_alt_count": 5,
        "tumor_depth": 76,
        "tumor_vaf": 0.0658,
        "normal_alt_count": 1,
        "normal_depth": 43,
        "normal_vaf": 0.0233,
        "alt_baseq_median": 37.0,
        "alt_baseq_min": 32.0,
        "alt_baseq_lt20": 0,
        "alt_mapq_median": 60.0,
        "alt_mapq_lt20": 1,
        "alt_nm_median": 1.0,
        "alt_softclip_mean": 0.0,
        "alt_distinct_starts": 5,
        "strand_fisher_p": 0.35799,
        "alt_frac_near_end_30bp": 1.0,
        "ref_frac_near_end_8bp": 0.24,
        "window_mismatch_rate_d3_0_12": 0.0,
        "normal_alt_read_is_final_cycle": 1,
        "normal_alt_nm": 2.0,
    },
}

adj = {
    "reasoning_trace": (
        "1) Extractor run: tumor 76x, 5 alt (VAF 0.066), alt BQ median 37/min 32, alt MQ median 60 (one read MQ 13), "
        "strand 4F/1R (Fisher p=0.358), 5 distinct fragment starts, 0 dup/secondary/softclip; normal 43x, 1 alt read. "
        "2) Initial concern: all 5 tumor alt reads carry the variant within 8bp of a read end (extractor alt_frac_near_end_30=1.0). "
        "3) Copied the extraction approach into three workdir scripts to look deeper (shared script untouched): "
        "(a) VAR0249_custom_view.py dumped every alt read: reads are 107M/99M/102M/92M/60M, CIGARs clean, the 4 forward "
        "reads have the variant 0/1/6/6 bases from the sequencing 3' end, NM=1 each (variant is the only mismatch), MAPQ 60; "
        "the 5th read is reverse-strand, MAPQ 13, NM=2, variant 8bp from its stored end (cycle ~8 of 60, i.e. near its 5' end); "
        "all 5 come from different tiles/lanes and distinct fragment starts (433-609bp inserts), 0 duplicates. "
        "(b) VAR0249_enddist.py quantified end distance: ref A reads are within 8bp of a read end only 17/71 times (24%), "
        "so 5/5 alt reads within 8bp is a coincidence with probability ~8e-4 - the one unusual feature of this locus. "
        "(c) VAR0249_consensus.py tested the artifact mechanism directly: across a +/-25bp window, mismatch-vs-consensus rate "
        "by distance-to-sequencing-3'-end (d3 0..12) is effectively 0 in both tumor and normal (~700 cells each side; the only "
        "'mismatch' cells at d3=0,1,6 are the candidate G calls themselves), and median BQ stays 42 through the final cycles in "
        "both samples. So there is no last-cycle error burst on these reads - the end clustering cannot be charged to a visible "
        "systematic mechanism. "
        "4) Weighing alternatives: random sequencing error is inconsistent with 5 high-BQ (32-42) alt reads when the measured "
        "per-base error rate here is ~0 and only ~0.1-0.8 error reads are expected at 76x; a duplicate/PCR stack is ruled out by "
        "5 distinct fragment starts on 5 tiles; misalignment is disfavored by clean CIGARs, NM=1, and MAPQ 60 on 4/5; germline het "
        "would be ~50% VAF in the normal, but the single normal G read sits exactly on the last cycle with NM=2 and BQ 32 (error-like). "
        "5) Residual doubt: modest strand skew (4F/1R, p=0.36) and the ~8e-4 end-clustering coincidence, so p_real 0.75 rather than higher; "
        "low alt count (5) limits how much positive evidence absence-of-artifact-signatures can carry, but every artifact hypothesis "
        "that would produce 5 clean high-quality reads is quantitatively worse. "
        "6) Verdict: real somatic SNV, subclonal (VAF ~6.6%), confidence medium."
    ),
    "verdict_object": verdict,
}

with open(WD + "/adjudication.json", "w") as f:
    json.dump(adj, f, indent=1)

print("wrote evidence.json (with derived_features) and adjudication.json")