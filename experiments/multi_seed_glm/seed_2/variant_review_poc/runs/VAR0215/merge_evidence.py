#!/usr/bin/env python
"""Merge shared-extractor output + custom derived features into a single evidence.json."""
import json, os
D = os.path.dirname(os.path.abspath(__file__))
shared = json.load(open(os.path.join(D, "evidence.json")))
cust = json.load(open(os.path.join(D, "evidence_custom.json")))
supp = json.load(open(os.path.join(D, "supp_checks.json")))
frag = json.load(open(os.path.join(D, "fragment_checks.json")))

merged = dict(shared)
merged["custom_features"] = {
    "extraction_notes": ("evidence.json = shared extract_pileup_features.py output, preserved "
                         "verbatim; custom_features below are derived from my modified copy "
                         "VAR0215_extractor.py plus supp_checks.py / fragment_checks.py "
                         "(read-only pysam analyses of the same alignment files)."),
    "bases_fwd_at_locus": cust["tumor"]["bases_fwd"],
    "bases_rev_at_locus": cust["tumor"]["bases_rev"],
    "normal_bases_fwd": cust["normal"]["bases_fwd"],
    "normal_bases_rev": cust["normal"]["bases_rev"],
    "alt_read_mates": cust["tumor"]["alt_read_mates"],
    "ref_reads_whose_mate_shows_alt": cust["tumor"]["ref_reads_whose_mate_shows_alt"],
    "alt_read_cigar_ops": supp["alt_ops"],
    "alt_qpos_fraction_of_read": supp["alt_qpos_over_qlen"],
    "alt_read_pair_role": supp["alt_tlen_sign"],
    "ref_enddist_within30_frac_baseline": supp["ref_enddist_within30_frac"],
    "ref_within30": supp["ref_within30"], "ref_n_baseline": supp["ref_n"],
    "prob_all_alt_one_strand_given_ref_mix": supp["prob_all_alt_same_strand_given_ref_mix"],
    "ref_fwd_frac": supp["ref_fwd_frac"],
    "n_molecules_at_locus": frag["n_frags"],
    "frags_with_both_mates_at_locus": frag["frags_with_both_reads_at_locus"],
    "alt_fragment_list": frag["alt_frags"],
    "fwd_mate_start_range": [frag["fwd_mate_start_min"], frag["fwd_mate_start_max"]],
    "rev_mate_start_max": frag["rev_mate_start_max"],
    "strand_readend_likelihood": frag["likelihoods"],
}
merged["custom_raw_files"] = ["evidence_custom.json", "supp_checks.json", "fragment_checks.json"]
with open(os.path.join(D, "evidence.json"), "w") as fh:
    json.dump(merged, fh, indent=2)
print("merged ->", os.path.join(D, "evidence.json"))