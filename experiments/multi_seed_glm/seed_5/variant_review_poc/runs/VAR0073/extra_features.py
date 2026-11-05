import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, json

CHROM, POS1 = "chr15", 70449440
POS0 = POS1 - 1  # 0-based
REF, ALT = "T", "G"

def nm_of(read):
    for tag, val in read.get_tags():
        if tag == "NM":
            return val
    return None

def survey(handle, name):
    res = {"sample": name, "reads": [], "nm_hist": {}, "base_hist": {}, "low_mq_read_count": 0}
    for col in handle.pileup(CHROM, POS0, POS0 + 1, truncate=True, min_baseq=0, min_mq=0):
        if col.reference_pos != POS0:
            continue
        for p in col.pileups:
            r = p.alignment
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                continue
            if p.is_del or p.is_refskip:
                continue
            qpos = p.query_position
            if qpos is None:
                continue
            base = r.query_sequence[qpos]
            bq = r.query_qualities[qpos]
            nm = nm_of(r)
            res["nm_hist"][nm] = res["nm_hist"].get(nm, 0) + 1
            res["base_hist"][base] = res["base_hist"].get(base, 0) + 1
            # read span info
            span = r.infer_read_length() or r.query_length
            res["reads"].append({
                "base": base, "bq": int(bq), "mq": r.mapping_quality,
                "strand": "-" if r.is_reverse else "+",
                "nm": nm, "span": span,
                "start_dist": qpos, "end_dist": span - qpos - 1,
                "read_start": r.reference_start + 1,
            })
    return res

out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    with opener() as h:
        out[name] = survey(h, name)

# summarize: NM of REF-carrying reads only, plus alt-read detail
summary = {}
for name, d in out.items():
    ref_reads = [r for r in d["reads"] if r["base"] == REF]
    alt_reads = [r for r in d["reads"] if r["base"] == ALT]
    other = [r for r in d["reads"] if r["base"] not in (REF, ALT)]
    def nmdist(rs):
        h = {}
        for r in rs:
            h[r["nm"]] = h.get(r["nm"], 0) + 1
        return h
    summary[name] = {
        "base_hist": d["base_hist"],
        "nm_hist_all": d["nm_hist"],
        "ref_nm_hist": nmdist(ref_reads),
        "alt_reads": alt_reads,
        "other_reads": other,
        "ref_read_starts": sorted(set(r["read_start"] for r in ref_reads)),
        "alt_read_starts": sorted(set(r["read_start"] for r in alt_reads)),
        "ref_mq_hist": {},
        "ref_bq_hist": {},
    }
    for r in ref_reads:
        summary[name]["ref_mq_hist"][r["mq"]] = summary[name]["ref_mq_hist"].get(r["mq"], 0) + 1
    # bucket bq
    for r in ref_reads:
        b = "lt20" if r["bq"] < 20 else ("20-29" if r["bq"] < 30 else "ge30")
        summary[name]["ref_bq_hist"][b] = summary[name]["ref_bq_hist"].get(b, 0) + 1

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0073/extra_features.json", "w") as f:
    json.dump(summary, f, indent=2, default=str)

print(json.dumps(summary, indent=2, default=str))