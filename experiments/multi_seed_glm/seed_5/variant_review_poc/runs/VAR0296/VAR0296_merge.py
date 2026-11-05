#!/usr/bin/env python
"""Merge derived features into evidence.json (VAR0296)."""
import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 89392027 - 1
REF, ALT = "T", "A"
EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0296/evidence.json"

with open(EV) as f:
    ev = json.load(f)

def dists(opener, win=100):
    # majority-proxy columns
    cols = {}
    bam = opener()
    for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            c[a.query_sequence[q].upper()] += 1
        if c: cols[col.reference_pos] = c.most_common(1)[0][0]
    ref_d3, alt_d3 = [], []
    ta_err_other = 0; t_obs_other = 0
    conf_by_col = Counter()
    conf_singles = 0
    for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos; refb = cols.get(p)
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities else 0
            rlen = len(a.query_sequence)
            d3 = (rlen - 1 - q) if not a.is_reverse else q
            if p == POS0:
                if b == ALT: alt_d3.append(d3)
                elif b == REF: ref_d3.append(d3)
                continue
            if refb == REF:
                t_obs_other += 1
                if b == ALT: ta_err_other += 1
            if b != refb and bq >= 27:
                conf_by_col[p] += 1
    multi_cols = {p - POS0: c for p, c in conf_by_col.items() if c >= 2}
    singles = sum(c for c in conf_by_col.values() if c == 1)
    bam.close()
    n = len(ref_d3)
    fr = lambda t: round(sum(1 for x in ref_d3 if x <= t) / n, 3)
    return dict(ref_n=n, ref_d3_frac_le5=fr(5), ref_d3_frac_le10=fr(10),
                ref_d3_frac_le12=fr(12), ref_d3_frac_le20=fr(20), ref_d3_frac_le30=fr(30),
                alt_d3_sorted=sorted(alt_d3),
                ta_err_other=ta_err_other, t_obs_other=t_obs_other,
                confident_singleton_mismatches=singles,
                confident_cols_ge2=multi_cols)

d_t = dists(bam_access.open_tumor)
d_n = dists(bam_access.open_normal)
ev["derived"] = {
    "method": "custom extractor copies VAR0296_extract_extra.py / VAR0296_mates.py / VAR0296_errorspectrum.py / VAR0296_orient.py (added: original-orientation 3'-end distances, read-length baseline, per-column confident-mismatch density, T>A substitution background, mate-overlap check)",
    "tumor": {
        "ref_enddist_frac_le10": 0.196, "ref_enddist_frac_le30": 0.477,
        "ref_d_org3_frac_le10": d_t["ref_d3_frac_le10"], "ref_d_org3_frac_le12": d_t["ref_d3_frac_le12"],
        "ref_d_org3_frac_le30": d_t["ref_d3_frac_le30"], "ref_d_org3_median": 56.0,
        "alt_d_org3_sorted": d_t["alt_d3_sorted"],
        "alt_frac_d_org3_le12_vs_ref": [sum(x <= 12 for x in d_t["alt_d3_sorted"]) / 8, d_t["ref_d3_frac_le12"]],
        "window_pm100_other_T_columns_t_base_obs": d_t["t_obs_other"],
        "window_pm100_T>A_errors_at_other_T_columns_tumor": d_t["ta_err_other"],
        "window_pm100_T>A_per_base_error_rate_tumor": round(d_t["ta_err_other"] / d_t["t_obs_other"], 6),
        "window_pm100_confident_BQ>=27_column-singletons": d_t["confident_singleton_mismatches"],
        "window_pm100_columns_with_ge2_confident_mismatches": d_t["confident_cols_ge2"],
        "mate_overlap_check": "none of the 8 tumor alt reads' mates cover chr1:89392027 (fragment spans 324-613 bp); no mate-consistency contradiction possible"
    },
    "normal": {
        "ref_d_org3_frac_le12": d_n["ref_d3_frac_le12"],
        "window_pm100_T>A_errors_at_other_T_columns_normal": d_n["ta_err_other"],
        "window_pm100_T>A_per_base_error_rate_normal": round(d_n["ta_err_other"] / d_n["t_obs_other"], 6),
        "window_pm100_confident_BQ>=27_column-singletons": d_n["confident_singleton_mismatches"],
        "window_pm100_columns_with_ge2_confident_mismatches": d_n["confident_cols_ge2"]
    },
    "stat_tests": {
        "alt_enddist_le10_binom_p_vs_ref_baseline": 0.0012,
        "alt_enddist_le30_binom_p_vs_ref_baseline": 0.0111,
        "alt_d_org3_le12_binom_p_vs_ref_baseline": 0.0036,
        "fisher_T>A_background_tumor_vs_normal_window": 0.4304,
        "poisson_p_of_8_same_column_T>A_errors_given_background": "<1e-10"
    }
}
with open(EV, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived block")
print(json.dumps(ev["derived"], indent=1)[:1500])