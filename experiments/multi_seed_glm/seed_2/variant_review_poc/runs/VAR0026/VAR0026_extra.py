import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr3", 135059392 - 1, "C", "A"

def collect(handle, sample):
    ref_nm, alt_nm, nm_all, pos_in_read, quals = [], [], [], [], []
    for r in fetch(handle):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None or r.query_qualities is None:
            continue
        qpos = None
        for query_p, ref_p in r.get_aligned_pairs(matches_only=True):
            if ref_p == POS0:
                qpos = query_p
                break
        if qpos is None:
            continue
        nm_all.append(r.get_tag("NM") if r.has_tag("NM") else None)
        base = seq[qpos]
        quals.append(r.query_qualities[qpos])
        # distance to nearest read end
        ed = min(qpos, r.query_length - 1 - qpos)
        if base == ALT:
            alt_nm.append(nm_all[-1])
            pos_in_read.append(qpos / r.query_length)
        elif base == REF:
            ref_nm.append(nm_all[-1])
    out = {
        "sample": sample,
        "ref_n": len(ref_nm),
        "alt_n": len(alt_nm),
        "ref_nm_median": statistics.median(ref_nm) if ref_nm else None,
        "ref_nm_mean": (sum(ref_nm) / len(ref_nm)) if ref_nm else None,
        "alt_nm_median": statistics.median(alt_nm) if alt_nm else None,
        "alt_nm_mean": (sum(alt_nm) / len(alt_nm)) if alt_nm else None,
        "alt_frac_readpos": pos_in_read,
        "alt_bq_all": quals if sample == "tumor" else None,
    }
    return out

def fetch(handle):
    return handle.fetch(CHROM, POS0 - 200, POS0 + 200)

res = {}
t = collect(open_tumor(), "tumor")
n = collect(open_normal(), "normal")
res["extra_tumor"] = t
res["extra_normal"] = n
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0026/extra_features.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps({k: v for k, v in res.items()}, indent=1, default=str))