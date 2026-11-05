#!/usr/bin/env python
"""Supplementary read-level views for VAR0074 (my own copy; runs in my workdir).

Adds: ref-read NM stats (to compare against alt-read NM), exact position of the
variant base within each read (fractional), local context bases from the reads
themselves, alt-read length distribution, and alt reads' insert-size/mate info.
Read-only on the alignments.
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 13378066, "C", "T"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            seq = aln.query_sequence
            base = seq[qpos].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = aln.query_length or len(seq)
            # context bases from the same read (flanks of the variant base)
            l5 = seq[qpos - 5:qpos].upper() if qpos >= 5 else seq[:qpos].upper()
            r5 = seq[qpos + 1:qpos + 6].upper() if qpos + 6 <= qlen else seq[qpos + 1:].upper()
            rec = dict(base=base, mapq=int(aln.mapping_quality), nm=nm, qlen=qlen,
                       frac=qpos / (qlen - 1) if qlen > 1 else None,
                       is_rev=bool(aln.is_reverse), is_dup=bool(aln.is_duplicate),
                       is_sec=bool(aln.is_secondary or aln.is_supplementary),
                       start=int(aln.reference_start), end_dist=min(qpos, qlen - 1 - qpos),
                       left5=l5, right5=r5)
            try:
                rec["tlen"] = int(aln.template_length)
            except Exception:
                rec["tlen"] = None
            out.append(rec)
    return out

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=min(vals), max=max(vals))

def summarize(recs, label):
    prim = [r for r in recs if not r["is_sec"]]
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    s = dict(label=label, n_reads=len(recs), ref_n=len(ref), alt_n=len(alt))
    s["nm_ref"] = agg([r["nm"] for r in ref])
    s["nm_alt"] = agg([r["nm"] for r in alt])
    s["nm1plus_ref_frac"] = round(sum(1 for r in ref if (r["nm"] or 0) >= 1) / max(len(ref), 1), 3)
    s["nm1plus_alt_frac"] = round(sum(1 for r in alt if (r["nm"] or 0) >= 1) / max(len(alt), 1), 3)
    s["qlen"] = agg([r["qlen"] for r in alt])
    s["frac_in_read_alt"] = agg([r["frac"] for r in alt])
    s["frac_in_read_ref"] = agg([r["frac"] for r in ref])
    s["alt_frac_lt0p25_of_read_pos"] = round(sum(1 for r in alt if r["frac"] is not None and r["frac"] < 0.25) / max(len(alt), 1), 3)
    s["alt_frac_lt0p25_ref"] = round(sum(1 for r in ref if r["frac"] is not None and r["frac"] < 0.25) / max(len(ref), 1), 3)
    s["alt_contexts"] = sorted((r["left5"] + "[" + ALT + "]" + r["right5"]) for r in alt)
    s["ref_context_top"] = sorted(((r["left5"] + "[" + REF + "]" + r["right5"]) for r in ref))[:6]
    s["alt_mapq_strata"] = dict(
        mq_ge60=sum(1 for r in alt if r["mapq"] >= 60),
        mq_20_59=sum(1 for r in alt if 20 <= r["mapq"] < 60),
        mq_lt20=sum(1 for r in alt if r["mapq"] < 20))
    s["ref_mapq_strata"] = dict(
        mq_ge60=sum(1 for r in ref if r["mapq"] >= 60),
        mq_20_59=sum(1 for r in ref if 20 <= r["mapq"] < 60),
        mq_lt20=sum(1 for r in ref if r["mapq"] < 20))
    # strand split restricted to the higher-quality, mid-read alt reads (drop the
    # obvious end-of-read, lowBQ or lowMQ reads) to see if strand bias survives
    clean_alt = [r for r in alt if r["end_dist"] > 5 and r["mapq"] >= 20]
    s["alt_minus_end_lowmq"] = dict(
        n=len(clean_alt),
        fwd=sum(1 for r in clean_alt if not r["is_rev"]),
        rev=sum(1 for r in clean_alt if r["is_rev"]),
        distinct_starts=len({r["start"] for r in clean_alt}))
    s["alt_read_detail"] = [dict(start=r["start"], strand=("-" if r["is_rev"] else "+"),
                                 mapq=r["mapq"], nm=r["nm"], end_dist=r["end_dist"],
                                 qlen=r["qlen"], tlen=r["tlen"]) for r in alt]
    return s

def main():
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0074/extra_views.json"
    bt = bam_access.open_tumor()
    tumor = collect(bt); bt.close()
    bn = bam_access.open_normal()
    normal = collect(bn); bn.close()
    report = dict(variant_id="VAR0074", locus=f"{CHROM}:{POS1}",
                  tumor=summarize(tumor, "tumor"), normal=summarize(normal, "normal"))
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2)
    # quick console view
    t = report["tumor"]
    print("TUMOR nm_ref:", t["nm_ref"], "nm1plus_ref_frac:", t["nm1plus_ref_frac"])
    print("TUMOR nm_alt:", t["nm_alt"], "nm1plus_alt_frac:", t["nm1plus_alt_frac"])
    print("TUMOR alt frac_in_read:", t["frac_in_read_alt"], " frac<0.25:", t["alt_frac_lt0p25_of_read_pos"], " ref frac<0.25:", t["alt_frac_lt0p25_ref"])
    print("TUMOR alt mapq strata:", t["alt_mapq_strata"], " ref:", t["ref_mapq_strata"])
    print("TUMOR clean alt (end_dist>5 & mq>=20):", t["alt_minus_end_lowmq"])
    print("TUMOR alt contexts:", t["alt_contexts"])
    print("TUMOR qlen:", t["qlen"])
    n = report["normal"]
    print("NORMAL ref_n:", n["ref_n"], "alt_n:", n["alt_n"], "nm_ref:", n["nm_ref"])

if __name__ == "__main__":
    main()