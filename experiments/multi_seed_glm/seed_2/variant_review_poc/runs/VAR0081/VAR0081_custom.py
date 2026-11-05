#!/usr/bin/env python
"""Custom comparison view for VAR0081: same features, ref reads vs alt reads.
Also: read-length context, per-read detail for both, and normal nearby-window scan."""
import os, sys, json, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS1 - 1


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            qlen = aln.query_length or 0
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            rows.append(dict(read=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=aln.is_reverse, end_dist=end_dist, qlen=qlen, nm=nm, softclip=sc,
                             dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                             qc=aln.is_qcfail, start=int(aln.reference_start)))
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qc"])]
    return rows, prim


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 2), median=st.median(vals),
                min=min(vals), max=max(vals))


out = {}
bt, bn = bam_access.open_tumor(), bam_access.open_normal()
for tag, bam in (("tumor", bt), ("normal", bn)):
    raw, prim = collect(bam)
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    s = dict(depth=len(prim), ref=len(ref), alt=len(alt), other=len(oth))
    for name, grp in (("ref", ref), ("alt", alt), ("other", oth)):
        s[name] = dict(
            end_dist=agg([r["end_dist"] for r in grp]),
            end_dist_le5=sum(1 for r in grp if r["end_dist"] is not None and r["end_dist"] <= 5),
            end_dist_le10=sum(1 for r in grp if r["end_dist"] is not None and r["end_dist"] <= 10),
            end_dist_le30=sum(1 for r in grp if r["end_dist"] is not None and r["end_dist"] <= 30),
            end_dist_50pct=sum(1 for r in grp if r["end_dist"] is not None and r["end_dist"] <= r["qlen"] / 2 / 2),
            nm=agg([r["nm"] for r in grp]),
            nm_ge3=sum(1 for r in grp if r["nm"] is not None and r["nm"] >= 3),
            softclip=agg([r["softclip"] for r in grp]),
            sc_reads=sum(1 for r in grp if r["softclip"] > 0),
            bq=agg([r["bq"] for r in grp]),
            bq_lt20=sum(1 for r in grp if r["bq"] is not None and r["bq"] < 20),
            mapq=agg([r["mapq"] for r in grp]),
            mapq_lt40=sum(1 for r in grp if r["mapq"] < 40),
            qlen=agg([r["qlen"] for r in grp]),
            rev=sum(1 for r in grp if r["rev"]),
        )
    s["end_dist_hist"] = {str(i): sum(1 for r in prim if r["end_dist"] == i) for i in range(35)}
    s["read_table"] = [dict(base=r["base"], strand=("-" if r["rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                            end_dist=r["end_dist"], qlen=r["qlen"], nm=r["nm"], sc=r["softclip"],
                            start=r["start"], mate_pos=aln.next_reference_start if False else None)
                       for r in prim]
    out[tag] = s
    bam.close()

p = st.median([r["qlen"] for r in out["tumor"]["read_table"]])
out["note"] = "end_dist is min(qpos, qlen-1-qpos); a read's max possible min-end-dist is (qlen-1)//2"
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0081/custom_compare.json", "w"), indent=2)

for tag in ("tumor", "normal"):
    s = out[tag]
    print(f"== {tag}  depth={s['depth']} ref={s['ref']} alt={s['alt']} other={s['other']}")
    for name in ("ref", "alt", "other"):
        if not s[name]["end_dist"].get("n"):
            print(f"   {name}: none"); continue
        g = s[name]
        print(f"   {name}: n={g['end_dist']['n']} endDist med={g['end_dist']['median']} min={g['end_dist']['min']} "
              f"| <=5bp:{g['end_dist_le5']} <=10bp:{g['end_dist_le10']} <=30bp:{g['end_dist_le30']} "
              f"| fracNearEnd={round(g['end_dist_le5']/g['end_dist']['n'],3)} "
              f"| NM med={g['nm']['median']} nm>=3:{g['nm_ge3']} | BQ med={g['bq']['median']} <20:{g['bq_lt20']} "
              f"| MQ med={g['mapq']['median']} <40:{g['mapq_lt40']} | rev:{g['rev']} | sc>0:{g['sc_reads']} "
              f"| qlen med={g['qlen']['median']}")