import json
p = "evidence.json"
d = json.load(open(p))
d["derived_features"] = {
    "method": "custom pysam window/MD-tag checks via bam_access (custom_checks.py, custom2-6.py); read table with MD mismatch offsets",
    "tumor_ref_end_dist_le13_count": 14,
    "tumor_ref_end_dist_le13_frac": 0.40,
    "tumor_ref_end_dist_le5_count": 2,
    "tumor_ref_end_dist_le5_count_total": 35,
    "note_end_clustering": "3/3 alt reads within 13bp of read edge, but 40% of ref reads are too in this short-read pileup -> no enrichment; only 1/35 ref reads within 5bp vs 1/3 alt (fisher p~0.06)",
    "tumor_alt_md_tags": {
        "read1_- strand start 73231706": "MD=13C39 (single mismatch = variant site, offset 13; BQ 32, MQ 40)",
        "read2_+ strand start 73231712": "MD=7C47 (single mismatch = variant site, offset 7; BQ 42, MQ 43)",
        "read3_+ strand start 73231718": "MD=1C37A12A3 (variant at offset 1 from read start + 2 extra A-mismatches at offsets 39,52 -> discount as artifact read)"
    },
    "clean_alt_reads_after_discounting_artifact_read": 2,
    "region_noise": "scattered 1-3 read low-BQ (BQ 7-11) mismatches at many positions in +/-60bp window in both samples; one 5M3D48M3S ref read and one 26S30M MQ33 ref read nearby; site context TTGGCTTACCAAAG[C>G]TCCTGGGATTACAGGCG, no strong homopolymer or G-run repeat at the site",
    "normal_clean_alt_reads": 0,
    "normal_only_alt_read": "G BQ=11 MQ=13 cigar 11S48M -> misaligned/noise; plus one T BQ=11 read",
    "alt_mq_slightly_below_ref": True,
    "alt_reads_all_short_53_56bp": True,
    "long_interior_reads_showing_alt": 0,
    "long_reads_over_100bp_at_site": 10,
    "note_long_reads": "0/10 long (>100bp) reads carry alt; expected ~1 at VAF 7.9% (P=0.43) -> not informative"
}
json.dump(d, open(p, "w"), indent=2)
print("derived features added")
