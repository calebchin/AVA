import json
OUTD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0159"
with open(OUTD + "/evidence.json") as fh: ev = json.load(fh)
with open(OUTD + "/probe_tumor.json") as fh: t = json.load(fh)
with open(OUTD + "/probe_normal.json") as fh: n = json.load(fh)

def bins(offs):
    b = {}
    for o in offs: b[(o // 20) * 20] = b.get((o // 20) * 20, 0) + 1
    return dict(sorted(b.items()))

def offset_bins(samp):
    fwd, rev = [], []
    for r in samp["reads"]:
        if r["base"] == "G":
            (rev if r["strand"] == "-" else fwd).append(r["qpos"])
    return {"ref_read_fwd_offset_from_start_bins": bins(fwd),
            "ref_read_rev_offset_from_start_bins": bins(rev)}

derived = {
    "provenance": ("Derived in agent workdir via deep_probe.py (per-read MD mismatch offsets, mate starts, read "
                   "lengths, variant query offsets, read sequence context) and probe_ctx.py (flanking-position "
                   "pileups at min_base_quality=0). Shared extractor ran unmodified."),
    "tumor_alt_reads_extended": [
        {k: r.get(k) for k in ("qname","strand","ref_start","read_len","qpos","qpos_from_end","bq","mapq",
                               "nm_tag","cigar","mate_start","mate_rev","read_context")}
        for r in t["reads"] if r["base"] == "T"
    ],
    "tumor_ref_offset_bins": offset_bins(t),
    "normal_ref_offset_bins": offset_bins(n),
    "notes": {
        "same_start_alt_reads_distinct_fragments": ("the two alt reads sharing ref_start=188956592 differ in read "
            "length (75 vs 80) and mate_start (188956817 vs 188956828) -> distinct fragments, no duplicate stack"),
        "second_mismatches_on_alt_reads": ("the two alt reads with ref_start=188956592 carry extra MD-tag "
            "mismatches at query offset 36 (chr3:188956629, both reads) and 39 (chr3:188956632, one read); "
            "flanking pileups show these non-ref bases are ALL low base quality (<=20) -> noise, not a second variant"),
        "oxidative_damage_check": ("tumor other_base_count=0; no complementary-strand C evidence that would "
            "support an 8-oxoG-style G>T lesion"),
        "end_clustering_check": ("variant sits at query offsets 35/35/33/8 from read start and 39/44/32/58 from "
            "read end; 0 alt reads within 5 bp of an end; ref reads populate all offset bins 0-160"),
    },
}
for s in ("tumor", "normal"):
    try:
        with open(OUTD + f"/context_pileups_{s}.json") as fh:
            derived[f"flanking_pileups/{s}"] = json.load(fh)
    except FileNotFoundError:
        pass
ev["derived_features"] = derived
with open(OUTD + "/evidence.json", "w") as fh: json.dump(ev, fh, indent=2)
print("evidence.json updated")
