import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0256/evidence.json"
ev = json.load(open(p))
ev["custom_analysis"] = {
 "method": "deepdive.py: direct pysam per-read inspection via bam_access (open_tumor/open_normal); added read lengths, query-index position of the locus per read, terminal-10bp enrichment vs ref reads, per-read strand/bq/mapq/qpos table",
 "tumor": {
   "readlen_range": [52, 140],
   "alt_read_qpos": [1, 2, 2, 8, 8, 12, 17, 29, 33],
   "alt_reads_within_2bp_of_read_end": 3,
   "alt_reads_in_terminal_10bp": 5,
   "ref_reads_in_terminal_10bp": 21,
   "ref_terminal10_frac": 0.189,
   "alt_terminal10_frac": 0.556,
   "alt_reads_with_bq7": 4,
   "alt_strand_fwd_rev": "1/8",
   "ref_strand_fwd_rev": "60/51",
   "alt_reads_with_mapq_lt40": 2
 },
 "normal": {
   "alt_read_qpos": [42, 13, 18],
   "alt_reads_in_terminal_10bp": 0,
   "alt_reads_with_bq_lt12": 2,
   "alt_read_max_nm": 4,
   "alt_read_max_softclip": 9,
   "alt_vaf": 0.10,
   "tumor_vaf": 0.075
 },
 "note": "Normal carries the same alternate allele at a similar VAF to the tumor; alt reads in both samples are low-BQ and tumor alt reads cluster at the first 1-3 aligned bases (molecular 3' end) of reverse-strand reads."
}
json.dump(ev, open(p, "w"), indent=2)
print("evidence.json updated:", sorted(ev.keys()))
