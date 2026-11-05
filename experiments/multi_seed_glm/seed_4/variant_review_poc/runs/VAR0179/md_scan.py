import json, re, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr8", 2919712
POS0 = POS - 1

def md_subs(read):
    """[(1-based ref pos, ref_base_letter)] for substitutions in MD tag."""
    if not read.has_tag("MD"):
        return []
    md = read.get_tag("MD")
    rp = read.reference_start  # 0-based
    num = ""
    out = []
    for ch in md:
        if ch.isdigit():
            num += ch
            continue
        if ch == "^":
            if num:
                rp += int(num)
                num = ""
            continue  # deletion: letters skipped in MD after ^
        # substitution letter (ref base)
        if num:
            rp += int(num)
            num = ""
        out.append((rp + 1, ch))
        rp += 1
    return out

custom = {"note": "derived from MD tags / full-read inspection of fetched reads (custom_view.py, md_scan.py)",
          "tumor": {}, "normal": {}}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    subs_at_variant = {}
    subs_at_neighbors = {}  # positions within +-15bp of variant: count of reads with a substitution there
    read_bq_at = {}
    sub_positions_all = {}
    for read in f.fetch(CHROM, POS0, POS):
        base = bq = None
        for qq, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base, bq = read.query_sequence[qq], int(read.query_qualities[qq])
                break
        base = base if base else "del/skip"
        subs = md_subs(read)
        for p, rb in subs:
            sub_positions_all[p] = sub_positions_all.get(p, 0) + 1
            if abs(p - POS) <= 15:
                subs_at_neighbors[p] = subs_at_neighbors.get(p, 0) + 1
        if base == "T":
            subs_at_variant[read.query_name] = dict(
                strand="-" if read.is_reverse else "+", bq=bq, mapq=read.mapping_quality,
                nm=read.get_tag("NM") if read.has_tag("NM") else None,
                cigar=read.cigarstring, md=read.get_tag("MD") if read.has_tag("MD") else None,
                md_substitutions=[f"{p}{rb}" for p, rb in subs],
                ref_start=read.reference_start + 1, read_end=read.reference_end)
            read_bq_at[read.query_name] = bq
    f.close()
    custom[label] = {
        "reads_showing_T_at_variant": subs_at_variant,
        "substitution_counts_within_15bp_of_variant": {str(k): v for k, v in sorted(subs_at_neighbors.items())},
        "alt_reads_with_extra_subs": {k: v["md_substitutions"] for k, v in subs_at_variant.items()
                                      if len(v["md_substitutions"]) > 1},
        "neighbor_sub_counts_by_position": {str(k): subs_at_neighbors[k] for k in sorted(subs_at_neighbors)},
    }
# neighbor 2919720 highlight
custom["tumor"]["mismatch_frequency_at_2919720_any_read"] = custom["tumor"]["neighbor_sub_counts_by_position"].get("2919720", 0)

ev = json.load(open("evidence.json"))
ev["custom_features"] = custom
json.dump(ev, open("evidence.json", "w"), indent=2)
print(json.dumps(custom, indent=2))