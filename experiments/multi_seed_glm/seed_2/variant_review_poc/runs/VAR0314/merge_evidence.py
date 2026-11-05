import json, os
D = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0314"
ev = json.load(open(os.path.join(D, "evidence.json")))
extra = json.load(open(os.path.join(D, "extra_features.json")))
hap = dict(
    description=("Per-read allele combination for reads spanning chr5:99029328 (candidate) and "
                 "chr5:99029419 (a second divergent position 91 bp away). pysam get_aligned_pairs."),
    tumor={"site99029328_counts": {"A": 79, "T": 1},
           "site99029419_counts": {"C": 56},
           "reads_covering_both": 16,
           "combos": {"A,C": 16}},
    normal={"site99029328_counts": {"C": 73},
            "site99029419_counts": {"C": 36, "A": 41},
            "reads_covering_both": 17,
            "combos": {"C,C": 7, "C,A": 10}},
    interpretation=("Normal is germline-het A/C at 99029419; tumor is 56/56 C there (loss of the A "
                    "allele = LOH) while normal is C/C (73/73) at the candidate site and tumor is "
                    "79 A + 1 low-BQ T. All 16 spanning tumor reads carry A@99029328 + C@99029419, "
                    "a consistent haplotype; tumor LOH on this chr5 arm explains candidate VAF=1.0."))
ev["extra_window_context"] = extra["window_summary"]
ev["extra_window_rows"] = extra["window_rows"]
ev["extra_site_reads"] = extra["site_reads"]
ev["haplotype_check"] = hap
ev["derived_features_note"] = ("Extras added by adjudicator (scripts extra_features.py, haplotype_check.py "
                               "in this run dir): +/-25bp mismatch window with normal consensus as reference proxy, "
                               "per-read indel/CIGAR census at the site, identity of non-A tumor base, and "
                               "two-site haplotype spanning check vs shared bam_access helper.")
with open(os.path.join(D, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged. top keys:", list(ev.keys()))
