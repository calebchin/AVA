import json
base="/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0050/"
trace = """Step 1 - Ran the shared extractor at chr16:7587588 A>T. TUMOR: depth 83, ref 81, alt 2 (VAF 2.4%); NORMAL: depth 73, alt 0 -> not germline/shared.

Step 2 - Scrutinized the two alt reads via a modified copy (VAR0050_extractor.py) with a nofilter pileup, per-read NM background, per-read +/-3bp aligned-base detail, and a 13bp per-position consensus window (merge_ev.py merged these into evidence.json as "derived").
Key derived findings:
  a) Both alt reads are forward strand (2/0 vs ref 38f/43r); Fisher SB p=0.23 (not significant at n=2, but direction consistent).
  b) Alt base quality = 11 on BOTH reads (ref median BQ 42). The basecaller itself had almost no confidence at the variant base.
  c) NM=2 on both alt reads vs ref background NM median 0, mean 0.13 (n=81, max 6). Both alt reads are ~15x more divergent than the typical read here.
  d) Window consensus shows the neighborhood is exactly T,T,T,T,T,T,C,A,G,T,G,... (7587582-7587586 a 5bp T-homopolymer-adjacent run). Both alt reads deviate at TWO ADJACENT positions: T at 7587587 (consensus C, BQ27) and T at 7587588 (consensus A, BQ11) - a CC>TT dinucleotide substitution. No other deviated positions in +/-6bp in either sample (except 1 sporadic base each in tumor/normal at other sites).
  e) Alt reads: MAPQ 60, no softclips, no duplicates, 2 distinct fragment starts, proper pairs. One alt base 5bp from a read end; both within 30bp of an end.

Step 3 - Interpretation. Two independent-looking fragments (different starts, both MAPQ 60) that each carry a Q11/Q27 CC>TT adjacent double substitution inside a T-rich stretch is the signature of local misalignment/slide into the neighboring T-homopolymer region (or a systematic two-base sequencing error), not an independent point event. A true somatic SNV would not reproduce a coordinated two-base change on both supporting fragments with near-zero base quality, elevated NM vs a clean NM~0 background, and single-strand support. The absence in the normal (0/73) argues only against germline; it does not rescue a systematic misalignment artifact. MQ/duplicate/softclip features are uninformative here.

Step 4 - Weighing: every artifact axis that fires (strand uniformity, BQ 11, end proximity, NM=2, coordinated adjacent-mismatch pattern, T-rich context) outweighs the neutral features. The only genuinely favorable points (2 distinct starts, MQ 60) are expected of any pair of mapped reads. p_real low.

Verdict: ARTIFACT, p_real = 0.06, confidence medium-high (reported medium given n=2 alt reads)."""
vo = {
 "variant_id":"VAR0050",
 "verdict":"artifact",
 "p_real":0.06,
 "confidence":"medium",
 "decisive_features":[
  "both alt reads have a CC>TT two-adjacent-base change (T at 7587587 + A>T at 7587588) vs a clean consensus",
  "alt base quality 11 on both reads (ref median 42)",
  "NM=2 on both alt reads vs ref background NM median 0 / mean 0.13",
  "alt support forward-strand only: 2/0 (ref 38f/43r)",
  "one alt base 5bp from read end; both alt reads within 30bp of an end"
 ],
 "justification":"Tumor 2/83 (VAF 2.4%), normal 0/73. The two alt reads both map MQ60 from distinct starts, but every quality signal fails: base quality 11 at the variant on both reads (ref median 42), NM=2 on both vs a near-zero mismatch background (median 0, mean 0.13), and a window-consensus check shows both fragments carry an adjacent CC>TT dinucleotide change (7587587 C>T plus the candidate A>T) next to a 5bp homopolymer-T run. That coordinated two-base, single-strand, low-BQ pattern is local misalignment/slide into the T-rich tract, not an independent SNV; absence in the normal only excludes germline.",
 "key_features":{
  "tumor_depth":83,"tumor_alt":2,"tumor_vaf":0.0241,"normal_depth":73,"normal_alt":0,
  "alt_strand_fwd":2,"alt_strand_rev":0,"strand_bias_fisher_p":0.2292,
  "alt_baseq_median":11.0,"ref_baseq_median":42.0,"alt_baseq_lt20":2,
  "alt_mapq_median":60.0,"alt_mapq0":0,"alt_nm_median":2.0,"ref_nm_median_tumor":0,
  "ref_nm_mean_tumor":0.13,"alt_softclip":0,"alt_dup":0,"alt_distinct_starts":2,
  "alt_nearEnd_5bp":1,"alt_nearEnd_30bp":2,
  "adjacent_CtoT_at_7587587_both_reads":1,
  "window_hpoly_context":"7587582-7587586 = TTTTT adjacent to site"
 }
}
json.dump({"reasoning_trace":trace,"verdict_object":vo},open(base+"adjudication.json","w"),indent=2)
print("written")
