#!/usr/bin/env python
import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0136/"
with open(base + "evidence.json") as f:
    ev = json.load(f)
with open(base + "evidence_extra.json") as f:
    ex = json.load(f)
ev["extra_features"] = dict(
    derived_by="VAR0136_extra.py (my modified copy; changes noted in adjudication.json)",
    tumor=dict(
        ref_context_pm8=ex["tumor"]["ref_context_pm8"],
        ref_context_pm5=ex["tumor"]["ref_context_pm5"],
        max_homopolymer_run_pm5=ex["tumor"]["max_homopolymer_run_pm5"],
        n_alt_reads_primary=ex["tumor"]["n_alt_reads"],
        n_unique_alt_fragments=ex["tumor"]["n_unique_alt_fragments"],
        n_alt_fragments_with_both_mates_calling_alt=ex["tumor"]["n_alt_both_mates"],
        alt_read1=ex["tumor"]["alt_read1"], alt_read2=ex["tumor"]["alt_read2"],
        dup_marked_alt_reads=ex["tumor"]["dup_marked_alt_reads"],
        alt_reads_table=ex["tumor"]["alt_reads"],
        alt_nonvariant_mismatches_in_pm60_window=ex["tumor"]["alt_mm_in_window"],
        ref_nonvariant_mismatches_in_pm60_window=ex["tumor"]["ref_mm_in_window"],
        ref_nm=ex["tumor"]["ref_nm"]),
    normal=dict(
        ref_context_pm8=ex["normal"]["ref_context_pm8"],
        n_alt_reads_primary=ex["normal"]["n_alt_reads"],
        ref_nm=ex["normal"]["ref_nm"],
        ref_nonvariant_mismatches_in_pm60_window=ex["normal"]["ref_mm_in_window"]),
    normal_zero_alt_binomial_p_at_tumor_vaf=round((1 - ev["tumor"]["vaf_from_reads"]) ** ev["normal"]["primary_depth"], 5))
ev["note"] += " | extra_features block: mate-pair dedup, +/-60bp MD mismatch map, local context, dup-marked alt scan."
with open(base + "evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("merged")