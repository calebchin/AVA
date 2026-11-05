import json
e = json.load(open("evidence.json"))
e["custom_analysis"] = {
  "tool": "VAR0281_extractor.py copy + VAR0281_custom.py (bam_access MD-tag / neighbor-purity inspection)",
  "changes": "Added per-alt-read MD-tag mismatch maps, neighbor-position purity +-6bp in tumor and normal, and normal locus base counts.",
  "alt_read_MD_tags": [
    {"start": 37507826, "locus_md_offset": 103, "md": "103C2", "nm": 1, "bq_at_locus": 32, "end_dist": 2,
     "note": "only mismatch is the locus C>T; but alt sits 2bp from read end"},
    {"start": 37507899, "locus_md_offset": 30, "md": "6T23C6A20", "nm": 3, "bq_at_locus": 11,
     "note": "locus C mismatch + T mismatch at offset6 (16bp away) + A mismatch at offset37"},
    {"start": 37507900, "locus_md_offset": 29, "md": "29C3C0C1A7C12", "nm": 5, "bq_at_locus": 11,
     "note": "locus C mismatch + 4 more mismatches within 15bp (offsets 33,34,36,44), three more ref-C mismatches"},
    {"start": 37507902, "locus_md_offset": 27, "md": "27C2C0C0C1A0C20", "nm": 6, "bq_at_locus": 42,
     "note": "locus C mismatch + 5 more mismatches within 8bp (offsets 30,31,32,34,35), four more ref-C mismatches"}
  ],
  "alt_read_c_mismatch_cluster": "3 of 4 alt reads carry ref-C-site mismatches clustered within 2-17bp of the locus; reads 3 and 4 look locally damaged/misaligned",
  "alt_read_readend_geometry": "3 of 4 alt reads (starts 37507899/37507900/37507902) share identical read-end geometry, alt 27bp from the read end, all forward-strand, starts within 3bp of each other",
  "neighbor_purity_tumor_1pctC_error": "tumor neighbor C/T positions show 1-2 T errors per ~90 reads (offsets 3,4,5: 1-2 T), normal offset 4 shows 1 T, i.e. ~1% C-error baseline consistent with these same damaged reads",
  "normal_locus_counts": {"C": 55},
  "tumor_locus_counts": {"C": 88, "T": 4}
}
json.dump(e, open("evidence.json", "w"), indent=2)
print("merged")
