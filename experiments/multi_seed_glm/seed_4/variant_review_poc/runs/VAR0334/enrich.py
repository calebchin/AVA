import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0334/evidence.json"
d = json.load(open(p))
d["derived"] = {
  "analysis_note": "Features below were computed with custom_analysis.py / mate_check2.py / seq_tail.py (copies written in VAR0334/; extension of the shared extractor using bam_access and MD-tag mismatch enumeration).",
  "tumor_alt_mismatch_detail_per_read": [
    {"read": "K00139:315:HKKFGBBXX:5:2226:23137:3637", "strand": "-", "len": 70, "site_bq": 32, "nm": 4,
     "extra_mismatches": "A at rel -9 (bq37), A at rel -5 (bq42), A at rel -1 (bq22) besides site A (bq32); read tail contains a 16-A homopolymer run",
     "read_seq_tail": "TTTAAGAAAAAAAAAAAAAAAACTTTTAGTGTAT"},
    {"read": "K00139:315:HKKFGBBXX:1:1207:11931:44388", "strand": "-", "len": 56, "site_bq": 22, "nm": 1,
     "extra_mismatches": "none outside site; motif A-rich context 'TAAGATAAAGAAATAAAAAACTTTTAGTGTAT'"},
    {"read": "K00139:315:HKKFGBBXX:3:1222:17534:24311", "strand": "-", "len": 53, "site_bq": 27, "nm": 2,
     "extra_mismatches": "A at rel -5 (bq32) besides site (bq27); motif 'TTAAGATAAAAAAATAAAAAACTTTTAGTGTAT'"}
  ],
  "tumor_all_alt_reads_are_read2_reverse": True,
  "tumor_alt_read_end_distance_range_bp": [12, 17],
  "tumor_ref_read_end_dist_baseline": {"n": 172, "le10": 40, "le20": 44, "le30": 25, "gt30": 63},
  "tumor_ref_site_bq_median": 42.0,
  "tumor_alt_site_bq": [32, 22, 27],
  "normal_base_counts_at_site": {"G": 75, "A": 0},
  "mates_of_alt_reads": "none of the 3 mates overlaps the site (mate spans chr14:85048251-85048417 region); each alt observation is a single-end observation of a distinct molecule",
  "tumor_alt_frag_lengths_tlen": [-414, -447, -421],
  "interpretive_context": "All 3 alt reads carry a shared A-rich/low-complexity tail motif with variable A-homopolymer lengths and occasional BQ=11 bases; the G>A calls sit inside/near A-homopolymer runs, consistent with homopolymer slippage/alignment error rather than independent variant alleles."
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json enriched")
