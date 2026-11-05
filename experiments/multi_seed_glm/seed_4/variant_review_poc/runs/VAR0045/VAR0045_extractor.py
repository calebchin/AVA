import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import json

POS = (95038129 - 1)  # 0-based
out = {}

def scan(kind, fh):
    rows = []
    for r in fh.fetch("chr7", POS - 500, POS + 500):
        if r.mapping_quality == 0:
            pass
        ref_positions = r.get_reference_positions(full_length=True) if r.cigartuples else None
        # simpler: fetch pileup-free via query positions
        try:
            qpos = {p: i for i, p in enumerate(r.get_reference_positions())}
        except ValueError:
            continue
        if POS in qpos:
            b = r.query_sequence[qpos[POS]] if r.query_sequence else None
            q = r.query_qualities[qpos[POS]] if r.query_qualities else None
            rows.append({
                "name": r.query_name,
                "flag": r.flag,
                "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality,
                "base": b,
                "bq": q,
                "pos": qpos[POS],
                "read_len": r.query_length,
                "start": int(r.reference_start),
                "mate_start": int(r.next_reference_start) if r.next_reference_start >= 0 else None,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            })
    return rows

t = scan("tumor", open_tumor())
n = scan("normal", open_normal())

out["tumor_n_covering"] = len(t)
out["tumor_alt_rows"] = [r for r in t if r["base"] == "A"]
out["tumor_non_TA_rows"] = [r for r in t if r["base"] not in ("T", "A")]
out["normal_n_covering"] = len(n)
out["normal_non_TA_rows"] = [r for r in n if r["base"] not in ("T", "A")]

# For normal: base distribution
from collections import Counter
out["normal_bases"] = dict(Counter(r["base"] for r in n))
out["normal_bq_lt20_nonref"] = [r for r in n if r["base"] != "T" and (r["bq"] or 0) < 20]

# Alt read mates: do fragment pairs overlap? mate start vs read span
alts = out["tumor_alt_rows"]
for r in alts:
    r["read_end_est"] = r["start"] + (r["read_len"] or 0)
    r["mate_overlaps_locus"] = (r["mate_start"] is not None and r["mate_start"] <= POS < r["mate_start"] + (r["read_len"] or 150))

# Check mates of alt reads for alt base at overlapping position (tumor)
by_name_start = {}
for r in t:
    key = (r["name"], r["strand"])
    by_name_start.setdefault((r["name"]), []).append(r)

mate_info = []
for a in alts:
    for other in by_name_start.get(a["name"], []):
        if other is a:
            continue
        mate_info.append({
            "mate_base_at_locus": other["base"],
            "mate_bq": other["bq"],
            "mate_strand": other["strand"],
            "mate_start": other["start"],
        })
out["tumor_alt_mate_info"] = mate_info

# Neighborhood: bases at pos-1 .. pos+1 in tumor to spot homopolymer/error context
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0045/extra_features.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps({
    "tumor_covering": out["tumor_n_covering"],
    "normal_covering": out["normal_n_covering"],
    "normal_bases": out["normal_bases"],
    "normal_non_TA": out["normal_non_TA_rows"],
    "alt_mate_info": out["tumor_alt_mate_info"],
    "tumor_non_TA": out["tumor_non_TA_rows"],
}, indent=1))