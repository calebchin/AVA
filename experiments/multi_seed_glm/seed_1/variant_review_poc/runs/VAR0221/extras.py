import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 169936372, "T", "G"  # 0-based pos

def analyze(handle, name):
    out = {"sample": name, "alt_reads": [], "ref_reads": [], "other": 0}
    for r in handle.fetch(CHROM, POS, POS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qs = r.query_qualities
        alen = r.reference_end - r.reference_start
        # find query offset of the locus position
        off = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS and qp is not None:
                off = qp
                break
        if off is None:
            out["other"] += 1
            continue
        base = seq[off]
        rec = {
            "strand": "+" if not r.is_reverse else "-",
            "bq": int(qs[off]) if qs else None,
            "mapq": int(r.mapping_quality),
            "start": int(r.reference_start),
            "end_dist": int(r.reference_end - 1 - POS),
            "start_dist": int(POS - r.reference_start),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "cigar": r.cigarstring,
            "dup": bool(r.is_duplicate),
            "mmp": None,  # mismatch positions (query offsets) other than the locus
            "mismatch_context": [],
        }
        # enumerate mismatches vs reference using read1 coordinates? simpler: use get_aligned_pairs with matches
        try:
            refseq = handle.get_reference_sequence(CHROM)
        except Exception:
            refseq = None
        mismatches = []
        for qp, rp in r.get_aligned_pairs():
            if qp is None or rp is None:
                continue
            if rp < POS - 10 or rp > POS + 10:
                continue
            if refseq is not None:
                rb = refseq[rp].upper()
                qb = seq[qp].upper()
                if qb != rb:
                    mismatches.append({"pos": rp, "ref": rb, "read": qb, "bq": int(qs[qp]) if qs else None})
        rec["mismatch_context"] = mismatches
        (out["alt_reads"] if base == ALT else out["ref_reads"] if base == REF else None)
        if base == ALT:
            out["alt_reads"].append(rec)
        elif base == REF:
            out["ref_reads"].append(rec)
        else:
            out["other"] += 1
    return out

def main():
    res = {}
    for h, nm in ((open_tumor(), "tumor"), (open_normal(), "normal")):
        res[nm] = analyze(h, nm)
        h.close()
    alt = res["tumor"]["alt_reads"]
    starts = sorted(set(r["start"] for r in alt))
    summ = {
        "alt_n": len(alt),
        "alt_distinct_starts": len(starts),
        "alt_starts": starts,
        "alt_start_hist": {},
        "alt_end_dist_list": sorted(r["end_dist"] for r in alt),
        "alt_start_dist_list": sorted(r["start_dist"] for r in alt),
        "alt_bq": sorted(r["bq"] for r in alt),
        "alt_nm": sorted(r["nm"] for r in alt),
        "alt_dup": sum(r["dup"] for r in alt),
        "alt_with_extra_mismatch_within_10bp": sum(1 for r in alt if any(m["pos"] != POS for m in r["mismatch_context"])),
        "alt_extra_mismatch_detail": [m for r in alt for m in r["mismatch_context"] if m["pos"] != POS],
        "ref_extra_mismatch_rate_within10bp": (sum(1 for r in res["tumor"]["ref_reads"] if any(m["pos"] != POS for m in r["mismatch_context"])), len(res["tumor"]["ref_reads"])),
        "normal_alt_n": len(res["normal"]["alt_reads"]),
        "normal_depth_check": len(res["normal"]["alt_reads"]) + len(res["normal"]["ref_reads"]) + res["normal"]["other"],
        "tumor_other": res["tumor"]["other"],
        "full": res,
    }
    hist = {}
    for r in alt:
        hist[r["start"]] = hist.get(r["start"], 0) + 1
    summ["alt_start_hist"] = hist
    print(json.dumps(summ, indent=1))

if __name__ == "__main__":
    main()