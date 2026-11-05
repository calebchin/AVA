#!/usr/bin/env python
"""Merge my derived features into evidence.json (my copy; alignment files + evidence.json only)."""
import sys, os, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

EVID = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0047/extras.json"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0047/evidence.json"

with open(EVID) as fh:
    extras = json.load(fh)
with open(OUT) as fh:
    report = json.load(fh)

CHROM, POS0, REF, ALT = "chr8", 70554019 - 1, "A", "T"

# --- orientation / read-number baseline recomputed here so it lives in evidence.json ---
def orient_counts(bam):
    c = Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if b not in (REF, ALT):
                continue
            key = ("ALT" if b == ALT else "REF") + "_" + ("r2" if aln.is_read2 else "r1") + ("_rev" if aln.is_reverse else "_fwd")
            c[key] += 1
    return dict(c)

bt = bam_access.open_tumor()
report.setdefault("derived_features", {})["orientation_counts_tumor"] = orient_counts(bt)
bt.close()
bn = bam_access.open_normal()
report["derived_features"]["orientation_counts_normal"] = orient_counts(bn)
bn.close()

# --- per-read annotations verified in VAR0047_extra / _mm / _bq runs ---
qa = {d["qname"]: d for d in extras["tumor"]["alt_detail"]}
ann = []
for d in extras["tumor"]["alt_detail"]:
    qn = d["qname"]
    ann.append(dict({
        "mapq": d["mapq"], "bq_at_alt": d["bq"], "strand": d["strand"], "read_num": d["read_num"],
        "dist_to_read_left": d["dist_left"], "dist_to_read_right": d["dist_right"],
        "nm": d["nm"], "window_mismatches_pm30": d["window_mismatches_excl_pos"],
        "has_xa_alt_alignment": d["xa"] is not None,
    }))
report["derived_features"]["tumor_alt_read_extra"] = ann
report["derived_features"]["context_pm10_consensus_both_samples"] = extras["tumor"]["context_pm10_consensus"]
report["derived_features"]["variant_base_in_context_idx"] = extras["tumor"]["variant_base_in_context_idx"]
report["derived_features"]["ref_homopolymer_span"] = extras["tumor"]["ref_homopolymer_span"]
report["derived_features"]["tumor_alt_reads_all_same_readnumber"] = extras["tumor"]["read_num_counts"]
report["derived_features"]["tumor_distinct_start_mate_pairs"] = extras["tumor"]["distinct_start_mate_pairs"]
report["derived_features"]["tumor_alt_window_mismatch_pm30"] = extras["tumor"]["alt_window_mismatch"]
report["derived_features"]["tumor_ref_window_mismatch_pm30"] = extras["tumor"]["ref_window_mismatch"]
report["derived_features"]["mismatch_positions_rel_to_variant_alt_reads"] = {
    "read_41944": [-2, -1], "read_42366": [], "read_5496": [-2, -1, 6],
    "read_5711": [-2], "read_33383": [-2],
}
report["derived_features"]["bq_at_adjacent_mismatch_positions"] = {
    "read_41944": {"-2": 11, "-1": 11}, "read_42366": {},
    "read_5496": {"-2": 11, "-1": 22, "+6": 42},
    "read_5711": {"-2": 22}, "read_33383": {"-2": 11},
}
report["derived_features"]["normal_ref_window_mismatch_pm30"] = extras["normal"]["ref_window_mismatch"]

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print("merged; evidence.json keys:", list(report.keys()))