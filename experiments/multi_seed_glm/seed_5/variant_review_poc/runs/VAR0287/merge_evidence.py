import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0287/evidence.json"
ev = json.load(open(p))
custom = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0287/custom_checks.json"))
# keep only the compact, relevant derived fields (drop the noisy windows)
ev["derived_features"] = {
    "tool": "custom_checks.py + md_check.py (own copies in run dir; shared scripts unmodified, imported via sys.path)",
    "md_tags_tumor_alt_reads": [
        {"qname": "K00139:315:HKKFGBBXX:7:2208:4552:24153", "nm": 3,
         "md": "9G12T82C24", "note": "variant at read base 106; 2 extra mismatches at read bases 10 and 23, ref 1-based 46701367(G) and 46701380(T)"},
        {"qname": "K00139:315:HKKFGBBXX:1:1113:22629:23538", "nm": 2,
         "md": "11T82C55", "note": "variant at read base 95; 1 extra mismatch at read base 12, ref 1-based 46701380(T)"},
        {"qname": "K00139:315:HKKFGBBXX:1:2227:8663:14818", "nm": 1,
         "md": "46C86", "note": "single mismatch IS the variant (read base 47)"},
        {"qname": "K00139:315:HKKFGBBXX:3:1123:5679:35282", "nm": 1,
         "md": "32C101", "note": "single mismatch IS the variant (read base 33)"},
    ],
    "tumor_ref_read_NM_mean": 0.173,
    "extra_mismatch_context": "the 3 extra mismatches of alt reads fall in an alternating T/G (TG-repeat-like) stretch of the reference; the same scattered non-ref bases are present at the SAME positions at similar low counts in the MATCHED NORMAL (e.g. G at 1-based 46701380: 4-5 tumor reads and 5-6 normal reads; A at 1-based 46701367: 2 tumor vs 3 normal) -> shared repeat-related base noise, not alt-read misalignment",
    "alt_reads_are_4_distinct_qnames": True,
    "alt_read_fragment_layout": "2 left-side reverse reads with mates at 46701100/46701171 and 2 right-side forward reads with mates at 46701577/46701666 -> 4 independent molecules, no overlapping mate pair doubling",
    "tumor_alt_position_pileup_0based_46701462": {"T": 4, "C": 54},
    "normal_alt_position_pileup_0based_46701462": {"T": 0, "C": 69},
    "trinucleotide_context": "T-C-T (1-based 46701462=ref T, 46701463=ref C, 46701464=ref T); no CpG, no obvious deamination context",
    "nonref_columns_within_15bp_of_variant": "none besides the variant site itself in either sample (checked 1-based 46701448-46701478)",
}
json.dump(ev, open(p, "w"), indent=2)
print("merged")
