import json

reasoning = """Step 1 - Extractor run at chr18:54239111 C>T. TUMOR: primary depth 204, ref 199, alt 4 (VAF 0.0197), 1 other base (A). NORMAL: depth 85, ref 84, alt 1 (VAF 0.0118).

Step 2 - Depth and counts. 4 alt reads at 204x depth = ~2% VAF. At this alt count, absence of artifact signatures would not be positive evidence - and there ARE artifact signatures here.

Step 3 - Strand evidence (extractor + custom pass). Tumor ref reads split 107 fwd / 92 rev (balanced), but the 4 alt reads are ALL forward (4/0). Normal ref is 37F/47R and the single normal alt read is also forward. Fisher p=0.128 is not significant at n=4, but a perfectly one-stranded pattern against a balanced background is the classic artifact geometry, especially with every other signal pointing the same way.

Step 4 - Read-position evidence (custom pass, corrected tuple unpacking). All 4 tumor alt reads are within 30 bp of a read end; 2 of 4 within 5 bp (end distances 3, 9, 22, 5). Ref reads show no such clustering. End-proximal alt support indicates read-end/polymerase error rather than a real allele, which should spread across read positions proportionally with ref.

Step 5 - Read quality context (custom pass). Alt reads' flanking bases are sloppy: low-Q(<20) counts within +/-15 bp of the site are 0, 5, 7, 3 for the four alt reads; base qualities at the site (22-37, median 27) sit below the tumor ref median (42). NM 1-2 on alt reads. One tumor alt read is also a duplicate-flagged stack member (dup=1).

Step 6 - Regional context (custom pass 2). Consensus around the site in tumor ref reads is AATATTTTTT[C]TTTAAAAGAC: the ref C is flanked by poly-T homopolymer runs on both sides, and alt reads render the interval as TTTTTT[T]TTT(T) - the alt T simply extends a T-run, a well-known C>T misincorporation class. A +/-150 bp scan finds NO other position with >=3 non-consensus bases, so this is not a globally noisy region - the site is just error-prone in this T-rich context.

Step 7 - Mates. All 4 tumor alt reads have mates starting ~370-513 bp downstream that do not cover the site, so no independent mate confirmation is possible.

Step 8 - Normal evidence. 1/84 alt read with base quality 11 (well below normal ref median 42), forward strand, within 30 bp of read end - a low-level random error, not germline signal; but it confirms the position produces stray errors in normal tissue too.

Step 9 - Integration. Real-variant points: all MQ 60, moderate BQ, 4 distinct fragment starts. Artifact points: perfectly one-stranded alt support against balanced ref; 100% of alt reads near read ends with half within 5 bp; C>T inside a flanking poly-T context; sloppy flanking base qualities on 3 of 4 alt reads; a BQ-11 forward-strand alt read in the normal; overall 2% VAF. Verdict: technical artifact."""

verdict = {
  "variant_id": "VAR0304",
  "verdict": "artifact",
  "p_real": 0.05,
  "confidence": "medium",
  "decisive_features": [
    "tumor alt reads 4/204 (VAF 0.0197), all 4 forward-strand vs ref 107F/92R",
    "all 4 alt reads within 30bp of read end; 2 within 5bp (end_dist 3,9,22,5)",
    "consensus context AATATTTTTT[C]TTTAAAAGAC: C>T inside flanking poly-T runs",
    "low-Q(<20) flanking bases within +/-15bp per alt read: 0,5,7,3; alt BQ med 27 vs ref 42",
    "normal alt 1/85 forward-strand read with BQ 11 (stray-error class, not germline)"
  ],
  "justification": "Four tumor alt reads at 2% VAF, all forward-strand against balanced ref (4/0 vs 107F/92R), and all within 30bp of a read end (2 within 5bp). The ref C is flanked by poly-T runs (AATATTTTTTCTTTAAAAGAC) and alt reads read it as an extension of a T-run, the classic C>T misincorporation context; 3 of 4 alt reads carry multiple low-Q flanking bases. One additional alt read in the normal is a single BQ-11 forward-strand read - a random error, not germline. MQ60 and distinct starts are the only real-leaning features and do not outweigh one-stranded, end-proximal, T-context error geometry.",
  "key_features": {
    "tumor_depth": 204, "tumor_alt": 4, "tumor_vaf": 0.0197,
    "tumor_alt_strand_f_r": "4/0", "tumor_ref_strand_f_r": "107/92",
    "tumor_strand_bias_fisher_p": 0.128,
    "tumor_alt_baseq_median": 27.0, "tumor_alt_baseq_min": 22.0, "tumor_ref_baseq_median": 42.0,
    "tumor_alt_mapq_median": 60.0,
    "tumor_alt_end_dist_list": [3, 9, 22, 5],
    "tumor_alt_within_5bp_of_end": 2, "tumor_alt_within_30bp_of_end": 4,
    "tumor_alt_nm_median": 1.5, "tumor_alt_softclip": 0,
    "tumor_alt_distinct_starts": 4, "tumor_alt_duplicate": 1,
    "tumor_alt_lowq_lt20_within15bp_per_read": [0, 5, 7, 3],
    "tumor_alt_mate_covers_site": "no (mates start 370-513bp downstream)",
    "consensus_context_p10": "AATATTTTTTCTTTAAAAGAC",
    "window_scan_pm150bp_other_nonconsensus_positions": 0,
    "normal_alt_count": 1, "normal_alt_baseq": 11.0, "normal_alt_strand_f_r": "1/0",
    "normal_alt_within_30bp_of_end": 1
  }
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0304/adjudication.json", "w") as f:
    json.dump({"reasoning_trace": reasoning, "verdict_object": verdict}, f, indent=2)
print("written")
