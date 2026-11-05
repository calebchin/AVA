"""Merge custom-derived features into evidence.json."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0008"
ev = json.load(open(f"{P}/evidence.json"))
dig = json.load(open(f"{P}/custom_dig.json"))

def alt_records(rows):
    out = []
    for x in rows:
        if x["read_base"] == "G":  # alt allele (stored seq is fwd-ref oriented; confirmed via NM=0 MD reads)
            out.append(x)
    return out

custom = {
    "orientation_note": (
        "Stored query_sequence is forward-reference oriented for both strands "
        "(NM=0/MD-clean reads on BOTH strands store 'A' at this ref-A site), so read bases "
        "are read directly in forward space; extractor's ref/alt counting is therefore consistent."
    ),
    "ref_base_confirmed": "A (both-strand NM=0, MD=match reads pile on 'A')",
    "tumor_alt_reads_detail": [],
    "normal_alt_reads_detail": [],
    "combined_alt_obs": {},
}
for sample in ("tumor", "normal"):
    alts = alt_records(dig[sample])
    recs = []
    for x in alts:
        recs.append({
            "strand": x["strand"], "bq": x["bq"], "mapq": x["mapq"],
            "read_len": x["read_len"], "ref_start": x["ref_start"],
            "site_cycle_from_ref_start_end": x["qpos_of_site"],
            "aligned_start_terminal": x["qpos_of_site"] == 0,
            "nm": x["nm"],
            "fwd_ctx_9mer": x["ctx_readspace"],
            "qctx_9mer": x["qctx"],
            "lowQ_neighbor_cycles": [i for i, q in enumerate(x["qctx"]) if q < 20 and i != 4],
        })
    custom[f"{sample}_alt_reads_detail"] = recs

n_alt_total = len(custom["tumor_alt_reads_detail"]) + len(custom["normal_alt_reads_detail"])
rev_total = sum(1 for s in ("tumor", "normal") for x in custom[f"{s}_alt_reads_detail"] if x["strand"] == "-")
gc_ctx_total = sum(1 for s in ("tumor", "normal")
                   for x in custom[f"{s}_alt_reads_detail"]
                   if x["fwd_ctx_9mer"].startswith("GCGCG") or x["fwd_ctx_9mer"].endswith("GCGCC"))
terminal = sum(1 for s in ("tumor", "normal") for x in custom[f"{s}_alt_reads_detail"] if x["aligned_start_terminal"])
bq7 = sum(1 for s in ("tumor", "normal") for x in custom[f"{s}_alt_reads_detail"] if x["bq"] <= 20)
custom["combined_alt_obs"] = {
    "total_alt_fragments_both_samples": n_alt_total,
    "alt_fragments_reverse_strand": rev_total,
    "alt_fragments_forward_strand": n_alt_total - rev_total,
    "alt_fragments_in_GCGC_repeat_ctx": gc_ctx_total,
    "alt_fragments_terminal_aligned_base": terminal,
    "alt_fragments_baseq_le20": bq7,
    "tumor_vaf": ev.get("tumor", {}).get("vaf_from_reads"),
    "normal_vaf": ev.get("normal", {}).get("vaf_from_reads"),
    "normal_alt_count": ev.get("normal", {}).get("alt_count"),
    "normal_depth": ev.get("normal", {}).get("primary_depth"),
}

ev["custom_features"] = custom
with open(f"{P}/evidence.json", "w") as f:
    json.dump(ev, f, indent=1)
print("merged; combined:", json.dumps(custom["combined_alt_obs"]))