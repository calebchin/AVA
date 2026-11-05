import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 141756013, "C", "T"
PAD = 60
start0 = POS - 1
wstart, wend = start0 - PAD, POS + PAD

def collect(f, name):
    ref_reads, alt_reads, other_reads = [], [], []
    for r in f.fetch(CHROM, start0, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        qpos = next((qp for qp, rp in r.get_aligned_pairs(with_seq=False) if rp == start0), None)
        if qpos is None:
            continue
        b = r.query_sequence[qpos].upper()
        rec = {"strand": "-" if r.is_reverse else "+", "base": b,
               "bq": int(r.query_qualities[qpos]), "mapq": r.mapping_quality,
               "nm": r.get_tag("NM") if r.has_tag("NM") else None,
               "start": r.reference_start, "qpos": qpos, "rlen": r.infer_query_length()}
        if b == REF: ref_reads.append(rec)
        elif b == ALT: alt_reads.append(rec)
        else: other_reads.append(rec)

    # per-read mismatches (BQ>=20) relative to variant within +/-PAD
    def mismatches():
        rows = []
        for r in f.fetch(CHROM, wstart, POS):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            mm = {rp - start0 for qp, rp, rb in r.get_aligned_pairs(with_seq=True)
                  if qp is not None and rp is not None and rb is not None
                  and wstart <= rp < wend
                  and rb.upper() != r.query_sequence[qp].upper()
                  and r.query_qualities[qp] >= 20}
            rows.append(sorted(mm))
        return rows

    out = {"sample": name, "ref_n": len(ref_reads), "alt_n": len(alt_reads),
           "other_n": len(other_reads), "other": other_reads,
           "ref_nm": sorted([r["nm"] for r in ref_reads if r["nm"] is not None]),
           "alt_nm": sorted([r["nm"] for r in alt_reads if r["nm"] is not None]),
           "alt_qpos_frac": sorted(round(r["qpos"]/r["rlen"], 3) for r in alt_reads if r["rlen"]),
           "ref_qpos_frac": sorted(round(r["qpos"]/r["rlen"], 3) for r in ref_reads if r["rlen"]),
           "alt_frag_starts": sorted(set(r["start"] for r in alt_reads)),
           "mm_sets": mismatches()}
    return out

t = collect(open_tumor(), "tumor")
n = collect(open_normal(), "normal")

def summarize(mms, site_base):
    """excluding the variant site itself, count reads with extra mismatches in window"""
    extra = sorted((len(m) - (1 if 0 in m else 0)) for m in mms)
    multi = [m for m in mms if len(m) - (1 if 0 in m else 0) >= 2]
    return {"reads": len(mms), "extra_mm_median": extra[len(extra)//2] if extra else None,
            "extra_mm_max": max(extra) if extra else None,
            "frac_zero_extra": sum(1 for e in extra if e == 0) / len(extra) if extra else None,
            "n_multi_ge2": len(multi), "example_multi": multi[:4]}

out = {"tumor": t, "normal": n,
       "tumor_mm_summary": summarize(t["mm_sets"], REF),
       "normal_mm_summary": summarize(n["mm_sets"], REF)}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0083/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=1, default=str)

print("TUMOR ref NM dist: min/med/max =", t["ref_nm"][0], t["ref_nm"][len(t["ref_nm"])//2], t["ref_nm"][-1])
print("TUMOR alt NM dist: min/med/max =", t["alt_nm"][0], t["alt_nm"][len(t["alt_nm"])//2], t["alt_nm"][-1], "all=", t["alt_nm"])
print("NORMAL ref NM dist: min/med/max =", n["ref_nm"][0], n["ref_nm"][len(n["ref_nm"])//2], n["ref_nm"][-1])
print("TUMOR other reads:", json.dumps(t["other"]))
print("NORMAL other reads:", json.dumps(n["other"]))
print("TUMOR alt qpos_frac: min/med/max =", t["alt_qpos_frac"][0], t["alt_qpos_frac"][len(t["alt_qpos_frac"])//2], t["alt_qpos_frac"][-1])
print("TUMOR ref qpos_frac: min/med/max =", t["ref_qpos_frac"][0], t["ref_qpos_frac"][len(t["ref_qpos_frac"])//2], t["ref_qpos_frac"][-1])
print("TUMOR mm summary:", json.dumps(out["tumor_mm_summary"]))
print("NORMAL mm summary:", json.dumps(out["normal_mm_summary"]))
print("alt distinct frag starts:", len(t["alt_frag_starts"]))
