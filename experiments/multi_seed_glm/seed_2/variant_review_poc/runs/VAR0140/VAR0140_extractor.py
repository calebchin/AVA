import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 77793808, "A", "G"
zero = POS - 1
W = 15  # window around site

def analyze(path_open, label):
    sam = path_open()
    out = {"label": label, "alt_reads": [], "ref_local_mismatch_counts": [],
           "ref_bq_at_site_hist": {}, "context_base_at_site": {}}
    for read in sam.fetch(CHROM, zero, POS + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        if not read.get_aligned_pairs(matches_only=True):
            continue
        # find aligned pair at site
        pair = None
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos == zero:
                pair = (qpos, rpos)
                break
        bq_at = read.query_qualities[pair[0]] if pair else None
        base_at = read.query_sequence[pair[0]] if pair else None
        # mismatches (diff base or indel) within +/- W bp of site
        mm = 0; mm_positions = []
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None: continue
            if abs(rpos - zero) <= W:
                bq = read.query_qualities[qpos]
                if bq is not None and bq < 15 and read.query_sequence[qpos] != "N":
                    pass  # low-bq mismatches are less meaningful; count all diffs below
            # count actual reference-differing ops in window using cigartuples
        mm2 = 0
        for op, olen in read.cigartuples or []:
            pass
        # simpler: use get_aligned_pairs with matches_only=False
        for qpos, rpos in read.get_aligned_pairs():
            if rpos is None:  # insertion
                if qpos is not None and read.query_qualities[qpos] >= 15: mm2 += 1; mm_positions.append(("I", qpos))
                continue
            if qpos is None:  # deletion
                if abs(rpos - zero) <= W: mm2 += 1; mm_positions.append(("D", rpos))
                continue
            if abs(rpos - zero) <= W:
                if read.query_sequence[qpos] != "=" and True:
                    pass
            # reference-differing base?
            try:
                if rpos >= 0 and qpos is not None:
                    refb = sam.get_reference_sequence  # not available generically
            except Exception:
                pass
        # use MD tag if present
        md = read.get_tag("MD") if read.has_tag("MD") else None
        nmm_md = None
        if md:
            import re
            # parse MD: rebuild mismatch positions in ref coords
            rpos = read.reference_start; num = ""
            mism = []
            for ch in md:
                if ch.isdigit(): num += ch
                else:
                    rpos += int(num) if num else 0; num = ""
                    if ch == "^": continue
                    mism.append(rpos); rpos += 1
            rpos += int(num) if num else 0
            nmm_md = len(mism)
            in_win = sum(1 for m in mism if abs(m - zero) <= W)
            out.setdefault("md_mismatches_in_win", []).append((read.query_name, nmm_md, in_win, mism, read.cigarstring))
        for read_local in []:
            pass
        rec = {"qname": read.query_name, "strand": "-" if read.is_reverse else "+",
               "base": base_at, "bq": bq_at, "nm": read.get_tag("NM") if read.has_tag("NM") else None,
               "mapq": read.mapping_quality, "start": read.reference_start, "end": read.reference_end}
        if base_at == ALT:
            out["alt_reads"].append(rec)
        elif base_at == REF:
            out["ref_local_mismatch_counts"].append(rec)
        out["context_base_at_site"][base_at] = out["context_base_at_site"].get(base_at, 0) + 1
    # aggregate
    if out.get("md_mismatches_in_win"):
        alt_names = {r["qname"] for r in out["alt_reads"]}
        out["alt_md_mismatch_positions"] = [m for (n, _, _, m, _) in out["md_mismatches_in_win"] if n in alt_names]
        ref_wins = [iw for (n, _, iw, _, _) in out["md_mismatches_in_win"] if n not in alt_names]
        out["ref_mean_window_mismatch"] = round(sum(ref_wins) / len(ref_wins), 3) if ref_wins else None
        out["ref_max_window_mismatch"] = max(ref_wins) if ref_wins else None
        out["ref_mean_nm"] = round(sum((r["nm"] or 0) for r in out["ref_local_mismatch_counts"]) / len(out["ref_local_mismatch_counts"]), 3)
    return out

res = {"tumor": analyze(open_tumor, "tumor"), "normal": analyze(open_normal, "normal")}
# trim big arrays
for s in res.values():
    s.pop("md_mismatches_in_win", None)
    s["ref_local_mismatch_counts"] = s["ref_local_mismatch_counts"][:0]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0140/derived_context.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))
