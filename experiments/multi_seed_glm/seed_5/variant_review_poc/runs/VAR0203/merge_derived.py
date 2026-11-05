import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0203/evidence.json"
with open(P) as f:
    ev = json.load(f)

ev["derived_features"] = {
    "context_window": "chr11:127384962-127385012 (inferred reference from read consensus; tumor and normal agree)",
    "local_sequence_context": "ref ...T-G-T... : variant G at 127384987 flanked by T at 127384986 and T at 127384988; 127384978-127385010 is T-rich/poly-T tract",
    "alt_read_1_detail": "K00139:315:HKKFGBBXX:3:2128:5324:+ qlen=92 NM=2: G>T at 127384987 bq=32 at query index 90/92 (1bp from 3' read end); ALSO carries unrelated A>G at 127384977 bq=42",
    "alt_read_2_detail": "K00139:315:HKKFGBBXX:3:1224:1954:+ qlen=59 NM=3: G>T at 127384987 bq=32 qi=47/59; ALSO carries C>T at 127384989 bq=32 and G>T at 127384995 bq=22, all T-shift mismatches clustered toward 3' end",
    "alt_t_shift_noise_reads_tumor": "independent fragments: 3:2103:14124:+ has C>T at 127384989 bq=27 and G>T at 127384991 bq=11 (no alt at 987); 3:1117:1801:+ T>G at 127384981 bq=11; 7:1219:26060:+ T>C bq=11 / T>G bq=11 at 127384996",
    "normal_noise_reads": "0 non-majority bases at 127384987 in 77 reads; background single-read noise elsewhere: G>T at 127384995 bq=11, C>A at 127384989 bq=11, T>G at 127384986 bq=11, A>G at 127384971 bq=11",
    "alt_baseq_vs_ref_context": "both alt bases called at bq=32 while the rest of those reads are mostly bq=42; ref median bq=42",
    "alt_read_end_positioning": "alt variant base sits at query position 90/92 (read 1) and 47/59 (read 2): 1/2 reads within 5bp of read end, 2/2 within 30bp, both in final third of forward-strand reads",
    "strand_of_alt_reads": "both alt reads forward (+); tumor ref reads 19F/31R; P(both F by chance | ref balance) ~= 0.14",
    "fragment_structure": "2 alt reads, 2 distinct fragment starts (127384897, 127384940), not a duplicate stack; both proper pairs",
    "alignment_quality": "no soft-clips, no indels (cigars 92M / 59M), mapq 60 all reads, so mismatches are base-level errors, not misalignment",
}

with open(P, "w") as f:
    json.dump(ev, f, indent=2)
print("merged derived_features into", P)