import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr4", 164755095  # 0-based

out = {"tumor_alt_reads": [], "tumor_all_reads": [], "normal_any_nonref": []}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    for r in f.fetch(CHROM, POS, POS + 1):
        base = None
        try:
            pairs = r.get_aligned_pairs(with_seq=False)
            idx = None
            for qp, rp in pairs:
                if rp == POS and qp is not None:
                    idx = qp
                    break
            base = r.query_sequence[idx] if (idx is not None and r.query_sequence) else None
        except Exception as e:
            base = "ERR:%s" % e
        rec = {
            "name": r.query_name,
            "flag": r.flag,
            "dup": bool(r.is_duplicate),
            "strand": "-" if r.is_reverse else "+",
            "pos_1based": r.reference_start + 1,
            "cigar": r.cigarstring,
            "mapq": r.mapping_quality,
            "mate": (r.next_reference_name, r.next_reference_start + 1 if r.next_reference_start >= 0 else None),
            "base_at_pos": base,
            "read_len": r.infer_query_length(),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        }
        if label == "tumor":
            out["tumor_all_reads"].append(rec)
            if base == "G":
                out["tumor_alt_reads"].append(rec)
        else:
            if base not in (None, "C"):
                out["normal_any_nonref"].append(rec)
    f.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0236/custom_view.json", "w") as fh:
    json.dump(out, fh, indent=1)
print("alt reads:", len(out["tumor_alt_reads"]), "total tumor:", len(out["tumor_all_reads"]), "normal nonref-ish:", len(out["normal_any_nonref"]))
print(json.dumps(out["tumor_alt_reads"], indent=1))