#!/usr/bin/env python
"""VAR0237: merge the base extractor record with the derived read-level features
from my extra views, saving the combined evidence.json in my workdir."""
import json

DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0237"

ev = json.load(open(f"{DIR}/evidence.json"))
md = json.load(open(f"{DIR}/VAR0237_md.json"))
hap = json.load(open(f"{DIR}/VAR0237_hap.json"))
bases = json.load(open(f"{DIR}/VAR0237_bases.json"))

t = ev["tumor"]
alt_rows = t["alt_read_table"]

# local haplotype groups (tumor reads grouped by call at 29359345/29359346)
groups = {}
seen = set()
for qn, r in hap["tumor"].items():
    key = f"call345={r['a0']}_call346={r['a1']}"
    g = groups.setdefault(key, dict(n=0, mapq=[], nm=[], md_mismatch_sets=set()))
    g["n"] += 1
    g["mapq"].append(r["mapq"])
    g["nm"].append(r["nm"])
    key_read = tuple(r["md_mism"]) if r["md_mism"] is not None else ("NA",)
    g["md_mismatch_sets"].add(key_read)
for g in groups.values():
    g["md_mismatch_sets"] = sorted(list(m) for m in g["md_mismatch_sets"])
    g["mapq"] = sorted(g["mapq"])
    g["nm"] = sorted(x for x in g["nm"] if x is not None)

# full-window MD mismatches of the 6 T-supporting reads (whole read, from md.py)
T_STARTS = [29359212, 29359234, 29359240, 29359245, 29359249, 29359266]
tread_mism = {}
for qn, mism in md.get("window_md", {}).items():
    tread_mism[qn] = mism

derived = dict(
    note=("Derived by VAR0237 (adjudicator) from the same two alignment files via the "
          "shared bam_access helper; base extractor record above is unchanged."),
    ref_read_baseline_g_calls=md["ref_baseline"],
    normal_ref_read_baseline_g_calls=md["normal_ref_baseline"],
    alt_read_mapq_list_tumor=sorted(r["mapq"] for r in alt_rows),
    alt_read_end_dist_list_tumor=sorted(r["end_dist"] for r in alt_rows),
    alt_read_ref_starts_tumor=T_STARTS,
    tumor_local_haplotype_groups_call345_call346=groups,
    base_composition_window_pm14_tumor=bases["tumor"],
    base_composition_window_pm14_normal=bases["normal"],
    key_derived_observations=[
        "All 6 T-supporting tumor reads call T at 29359345 AND ALSO A at the adjacent 29359346 (MD-confirmed); that A allele is ALSO seen on 8 other germline-haplotype reads in tumor and 11 reads in the matched normal, while the T is absent in all 40 normal reads.",
        "All 6 T-supporting reads have NM 3-4, while tumor ref reads at the site have NM mean 0.42 (median 0, max 3; 1/38 with NM>=3) and normal ref reads NM mean 0.57 (0/40 with NM>=3).",
        "The T-reads additionally mismatch at 29359263 (5/5 reads that cover it; G>T) and at 29359310 (3/6; T>A) - a tumor-only co-segregating mismatch constellation absent from all 40 normal reads.",
        "The 29359286 A allele marks the true germline G>A haplotype (8 tumor + 11 normal reads); none of the 6 T-reads carries it, so the T-reads are a distinct read family, not the A-haplotype.",
        "Alt-read mapqs 0/0/9/25/37/40 (median 17, 2 at MQ0) vs ref-read mapq median 48.5; ref reads also include 2 MQ0 reads (locus has a lower-mappability tail, but 2/6 alt reads at MQ0 is 10x the ref rate).",
        "6/6 alt reads on the reverse strand; ref strand split 10 fwd/28 rev, so the locus itself is reverse-skewed (Fisher strand-bias p=0.31).",
        "6 distinct fragment left-starts among alt reads (29359212/234/240/245/249/266), no duplicates, no secondary/supplementary, no soft-clipped bases; alt base quality 42 in all 6 reads.",
        "No 'other' base at the site; adjacent windows are otherwise clean in both samples.",
    ],
)
ev["derived_features"] = derived
with open(f"{DIR}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; evidence.json keys:", list(ev.keys()))