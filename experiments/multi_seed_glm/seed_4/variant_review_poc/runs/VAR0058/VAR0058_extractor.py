import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 72678009, "G", "T"
out = {"chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT}

def analyze(handle, label):
    reads = [r for r in handle.fetch(CHROM, POS-1, POS) if not r.is_unmapped]
    info = []
    ref_nms, alt_nms = [], []
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qpos = r.get_reference_positions(full_length=True)
        idx = None
        p0 = POS - 1
        for qi, rp in enumerate(qpos):
            if rp == p0:
                idx = qi
                break
        if idx is None:
            continue
        base = seq[idx]
        bq = r.query_qualities[idx] if r.query_qualities else None
        # distance to each read end in query space (aligned portion)
        aln = [(qi, rp) for qi, rp in enumerate(qpos) if rp is not None]
        dist_left = aln_idx = None
        left = aln[0][0]; right = aln[-1][0]
        dleft = idx - left
        dright = right - idx
        d = {"from_left_aln": dleft, "from_right_aln": dright}
        rec = {"name": r.query_name, "strand": "+" if not r.is_reverse else "-",
               "start": r.reference_start + 1, "end": r.reference_end,
               "base": base, "bq": bq, "mapq": r.mapping_quality,
               "nm": r.get_tag("NM") if r.has_tag("NM") else None,
               "softclip": (r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0]==4 else 0),
               "dist": d, "mate_start": r.next_reference_start + 1 if r.next_reference_start > 0 else None,
               "duplicate": r.is_duplicate, "proper": r.is_proper_pair}
        info.append(rec)
        if base == REF: ref_nms.append(rec["nm"])
        elif base == ALT: alt_nms.append(rec["nm"])
    alt_recs = [x for x in info if x["base"] == ALT]
    ref_recs = [x for x in info if x["base"] == REF]
    # mate overlap among alt reads: same fragment (name shared by pair) counted twice?
    frag_names = {}
    for x in alt_recs:
        frag_names.setdefault(x["name"], []).append(x)
    summary = {
        "depth": len(info),
        "ref": len(ref_recs), "alt": len(alt_recs),
        "alt_strand_f": sum(1 for x in alt_recs if x["strand"]=="+"),
        "alt_strand_r": sum(1 for x in alt_recs if x["strand"]=="-"),
        "alt_bq": sorted(x["bq"] for x in alt_recs),
        "alt_mapq": sorted(x["mapq"] for x in alt_recs),
        "alt_dist": [x["dist"] for x in alt_recs],
        "alt_nm": sorted(x["nm"] for x in alt_recs),
        "alt_fragments_same_pair_both_alt": sum(1 for k,v in frag_names.items() if len(v)>1),
        "alt_starts": sorted(x["start"] for x in alt_recs),
        "ref_nm_dist": sorted(ref_nms),
        "alt_details": alt_recs,
    }
    return summary

t = analyze(open_tumor(), "tumor")
n = analyze(open_normal(), "normal")
out["tumor"] = t
out["normal"] = n
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0058/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps({k: v for k, v in out["tumor"].items() if k != "alt_details"}, indent=1))
print("NORMAL:", json.dumps({k: v for k, v in out["normal"].items() if k != "alt_details"}))
