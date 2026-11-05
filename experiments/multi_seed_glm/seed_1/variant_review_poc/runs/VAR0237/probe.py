#!/usr/bin/env python
"""Custom probe for VAR0237 chr20:29359345 G>T.

Extra views beyond the base extractor:
  1. ref-read NM / MQ comparators at the locus
  2. per-read mismatch Positions for alt reads vs ref reads
  3. local sequence context around the locus (±10), homopolymer / indel adjacency
  4. neighborhood pileup (±10 bp): any nearby variant signal?
  5. alt reads' alignment block detail (indels nearby in CIGAR)
  6. alt-base position within read for all alt reads (position clustering)
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
REF, ALT = "G", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe_out.json"

report = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            cig = a.cigartuples or []
            has_indel_near = any(op in (1, 2) for op, l in cig)
            qlen = a.query_length or len(a.query_sequence or "")
            rows.append(dict(
                base=base, qpos=qpos, qlen=qlen, relpos=(round(qpos / max(qlen - 1, 1), 3) if (qpos is not None and qlen and qlen > 1) else None),
                mapq=int(a.mapping_quality), is_rev=a.is_reverse, nm=nm,
                cigar=[(op, l) for op, l in cig], has_indel_near=has_indel_near,
                ref_start=int(a.reference_start),
                is_dup=a.is_duplicate, is_sec=a.is_secondary, is_supp=a.is_supplementary,
                is_qcfail=a.is_qcfail,
            ))
    return rows

def summarize(rows):
    prim = [r for r in rows if not (r["is_dup"] or r["is_sec"] or r["is_supp"] or r["is_qcfail"]) and r["base"] is not None]
    out = {}
    for key in ("ref", "alt"):
        tgt = REF if key == "ref" else ALT
        sel = [r for r in prim if r["base"] == tgt]
        nm = [r["nm"] for r in sel if r["nm"] is not None]
        mq = [r["mapq"] for r in sel]
        out[key] = dict(
            n=len(sel),
            nm_mean=round(st.mean(nm), 3) if nm else None, nm_med=st.median(nm) if nm else None,
            nm_max=max(nm) if nm else None,
            mq0=sum(1 for m in mq if m == 0), mq_lt10=sum(1 for m in mq if m < 10),
            mq_lt20=sum(1 for m in mq if m < 20), mq_ge30=sum(1 for m in mq if m >= 30),
            mq_mean=round(st.mean(mq), 2) if mq else None,
            relpos=[r["relpos"] for r in sel],
            relpos_min=min(sel, key=lambda r: r["relpos"])["relpos"] if sel else None,
            relpos_max=max(sel, key=lambda r: r["relpos"])["relpos"] if sel else None,
        )
    out["indel_reads"] = sum(1 for r in prim if r["has_indel_near"])
    out["depth"] = len(prim)
    return out

for samp in ("tumor", "normal"):
    bam = bam_access.open_tumor() if samp == "tumor" else bam_access.open_normal()
    rows = collect(bam)
    s = summarize(rows)
    # per-alt-read mismatch analysis: compare alt vs ref for whether cigar has nearby indels
    alt_relpos = [r["relpos"] for r in rows if r["base"] == ALT]
    ref_relpos = [r["relpos"] for r in rows if r["base"] == REF]
    # neighborhood: bases at +/- 1..10 on reads covering here, count alt-like miscalls
    nb = {}
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 11, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            bq = a.query_qualities[q] if a.query_qualities is not None else 0
            if bq >= 20:
                cnt[b] = cnt.get(b, 0) + 1
        nb[clo := (p - POS0)] = cnt
    # consensus of neighborhood
    nb_cons = {d: "".join(max(c, key=c.get) for c in [v]) for d, v in nb.items()}
    nb_cons_str = "".join(nb_cons[d] for d in sorted(nb_cons))
    s["neighborhood_consensus(=11bp centered)"] = nb_cons_str
    s["neighborhood_counts"] = {str(d): nb[d] for d in sorted(nb) if abs(d) <= 3}
    report[samp] = s
    report[samp + "_alt_relpos_list"] = alt_relpos
    report[samp + "_read_detail"] = [
        {k: r[k] for k in ("base", "mapq", "is_rev", "nm", "cigar", "relpos", "ref_start")}
        for r in rows if r["base"] == ALT][:20]
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps({k: v for k, v in report.items() if not k.endswith("_read_detail")}, indent=2))