#!/usr/bin/env python
"""Supplementary read-level controls for VAR0290 (my own scratch analysis).

Uses bam_access (alignment files only, no annotations). Computes for TUMOR and
NORMAL at chr2:240185712 A>G:
  - REF-read end-distance distribution (background for judging alt end-clustering)
  - REF-read NM distribution (background mismatch burden)
  - read length distribution
  - per-alt-read read length + mate info, to see if alt reads are systematic
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr2", 240185712, "A", "G"
POS0 = POS1 - 1


def agg(v):
    v = [x for x in v if x is not None]
    if not v:
        return {"n": 0}
    return {"n": len(v), "mean": round(float(st.mean(v)), 2),
            "median": round(float(st.median(v)), 2),
            "min": float(min(v)), "max": float(max(v))}


def profile(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = ed = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                qlen = a.query_length or len(a.query_sequence)
                ed = min(qpos, qlen - 1 - qpos)
            else:
                qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            if base in (None, REF, ALT):
                rows.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                                 rev=a.is_reverse, ed=ed, nm=nm, qlen=qlen,
                                 start=int(a.reference_start),
                                 sec=bool(a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)))
    rows = [r for r in rows if not r["sec"]]
    return rows


out = {}
for name, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    rows = profile(bam)
    ref = [r for r in rows if r["base"] == REF]
    alt = [r for r in rows if r["base"] == ALT]
    qlens = agg([r["qlen"] for r in rows])
    ref_ed = agg([r["ed"] for r in ref])
    alt_ed = agg([r["ed"] for r in alt])
    ref_nm = agg([r["nm"] for r in ref])
    ref_frac_le30 = round(sum(1 for r in ref if r["ed"] is not None and r["ed"] <= 30) / max(1, len(ref)), 3)
    ref_frac_le5 = round(sum(1 for r in ref if r["ed"] is not None and r["ed"] <= 5) / max(1, len(ref)), 3)
    out[name] = {
        "read_len": qlens,
        "ref_end_dist": ref_ed, "ref_frac_end_le30": ref_frac_le30, "ref_frac_end_le5": ref_frac_le5,
        "alt_end_dist": alt_ed,
        "ref_nm": ref_nm,
        "ref_bq": agg([r["bq"] for r in ref]),
        "alt_rows": [dict(start=r["start"], strand="-" if r["rev"] else "+", bq=r["bq"],
                          mapq=r["mapq"], ed=r["ed"], nm=r["nm"], qlen=r["qlen"]) for r in alt],
    }

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")) as f:
    base = json.load(f)
base["ref_control_features"] = out
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json"), "w") as f:
    json.dump(base, f, indent=2)

print(json.dumps(out, indent=2))