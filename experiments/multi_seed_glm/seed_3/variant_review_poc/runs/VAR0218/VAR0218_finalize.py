import json

with open("evidence.json") as f:
    ev = json.load(f)

ev["derived_features"] = {
    "method_note": "Extra features computed from scripts VAR0218_custom_view.py, VAR0218_nm_check.py, VAR0218_mismatch_map.py (copies in workdir) using bam_access open_tumor/open_normal. Changes from shared extractor: none to shared script; only supplementary per-read analyses.",
    "tumor_ref_strand_balance_fwd_rev": [22, 23],
    "tumor_alt_strand_fwd0_rev": 0,
    "normal_ref_strand_fwd_rev": [13, 31],
    "nm_stats": {"ref_reads_n": 46, "ref_nm_median": 0, "ref_nm_mean": 0.98, "ref_nm_max": 3,
                 "alt_reads_n": 6, "alt_nm_median": 3.5, "alt_nm_mean": 4.17, "alt_nm_max": 7},
    "alt_reads_all_forward": 6,
    "alt_read_dist3_end": [3, 17, 19, 45, 25, 26],
    "alt_read_extra_mismatches_lowBQ": {
        "note": "Mismatches (vs pileup consensus) carried by each alt read outside the candidate locus, with base quality of errored base",
        "K00139:...1225:17392:5817 (start 17845707)": [["17845749 A>C BQ22"], ["17845750 G>T BQ11"]],
        "K00139:...1218:23888:8313 (start 17845721)": [["17845770 C>T BQ11"]],
        "K00139:...2121:10541:17578 (start 17845722)": [["17845750 G>T BQ11"], ["17845760 G>T BQ7"], ["17845770 C>T BQ11"]],
        "K00139:...1217:14215:26157 (start 17845729, 67M2D6M)": [["2bp deletion at 17845796"]],
        "K00139:...2201:21553:5606 (start 17845729, mapq40)": [["17845749 A>C BQ11"], ["17845760 G>T BQ7"], ["17845764 C>T BQ7"], ["17845766 G>T BQ7"], ["17845768 A>T BQ7"], ["17845770 C>T BQ7"]],
        "DUP K00139:...1225:? (start 17845730)": [["17845750 G>T BQ11"], ["17845760 G>T BQ7"], ["17845766 G>T BQ11"], ["17845776 A>T BQ11"], ["17845778 A>T BQ11"]]
    },
    "systematic_G_T_error_positions_among_alt_reads_BQ_lt_20": {
        "17845750": 3, "17845760": 3, "17845766": 2, "17845770": 3
    },
    "nearby_CIGAR_event_reads_in_tumor": "One ref read 52M2D5M (2bp del at ~17845750 region) and several 2I insert-containing reads; alt read family includes 67M2D6M read",
    "context_note": "Locus context on forward strand: GTGTC[A]GTGTG; all alt reads show GTGTC[G]...; error window 17845749-17845778 shows recurring G>T / A>T / C>T at BQ7-11 across 4 independent molecules"
}

with open("evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated")
