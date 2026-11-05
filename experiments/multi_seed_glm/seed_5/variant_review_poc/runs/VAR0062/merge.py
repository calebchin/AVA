import json
ev = json.load(open("evidence.json"))
extra = json.load(open("extra_features.json"))
mate_map = {
    "alt_reads_with_indel_within15bp": 0,
    "notes": "Custom probes (VAR0062_extra.py, extra2.py) via bam_access on the same 2 BAMs: (1) alt-molecule deconvolution -> 8 alt-read pileup rows resolve to 7 distinct QNAMEs/fragments: one fragment (qname K00139:315:HKKFGBBXX:5:2117:22020:14431) contributes both overlapping mates, both carrying T with BQ 42 (i.e. one fragment counted twice), so molecule-level VAF ~7/86=0.081; (2) no insertion/deletion CIGAR op within 15bp of chr14:28800268 on any alt or ref read; (3) zero additional mismatches within +/-20bp of the site on alt and ref reads (aligned-pairs vs reference); (4) alt absent in normal: 0/90 alt, 0/93 total alt rows."
}
ev["custom_features"] = {
    "alt_distinct_fragments_qname": 7,
    "alt_fragment_double_counted": "K00139:315:HKKFGBBXX:5:2117:22020:14431 (both mates T, BQ42)",
    "molecular_vaf_7frags_over_86": 0.081,
    "alt_reads_with_indel_within15bp": 0,
    "extra_mismatches_within20bp_alt_reads": 0,
    "extra_mismatches_within20bp_ref_reads": 0,
    "near_end_5bp_alt_reads": 1,
    "normal_alt_count": 0,
    "note": mate_map["notes"],
}
json.dump(ev, open("evidence.json", "w"), indent=2)
print("merged")
