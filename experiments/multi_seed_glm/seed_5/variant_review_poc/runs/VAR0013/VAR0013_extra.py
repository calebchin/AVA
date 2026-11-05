#!/usr/bin/env python
"""Extra read-level context for VAR0013 (private working-dir script).
Adds: full per-read tables for tumor+normal, NM baseline on ref reads,
mate-pair identity of the alt reads, and a +/-25bp window of every read's
base/BQ around the locus to see local mismatch context.
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr19", 11556735
POS0 = POS1 - 1

def rows(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(
                name=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                rev=a.is_reverse, nm=nm, sclip=sum(l for o, l in (a.cigartuples or []) if o == 4),
                dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                qcfail=a.is_qcfail, start=int(a.reference_start), end=int(a.reference_end or -1),
                mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
                qlen=a.query_length, end_dist=(min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos)
                                               if qpos is not None and a.query_length else None)))
    return out

def context_window(bam, half=25):
    """For each primary read covering POS0, list (offset, base, bq) at positions POS0-half..POS0+half."""
    recs = []
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                recs.append((a.query_name, col.reference_pos, None, None))
                continue
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            recs.append((a.query_name, col.reference_pos, a.query_sequence[qpos].upper(), bq))
    return recs

report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rs = rows(bam)
    prim = [r for r in rs if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])]
    ref = [r for r in prim if r["base"] == "T"]
    alt = [r for r in prim if r["base"] == "C"]
    oth = [r for r in prim if r["base"] not in (None, "T", "C")]
    nms_ref = [r["nm"] for r in ref if r["nm"] is not None]
    report[tag] = dict(
        all_reads=rs,
        ref_nm=dict(n=len(nms_ref), mean=round(st.mean(nms_ref), 2) if nms_ref else None,
                    median=st.median(nms_ref) if nms_ref else None,
                    min=min(nms_ref) if nms_ref else None, max=max(nms_ref) if nms_ref else None,
                    dist={k: nms_ref.count(k) for k in sorted(set(nms_ref))}),
        alt_names=[r["name"] for r in alt],
        alt_detail=alt,
        other_detail=oth,
        ref_end_dist=dict(mean=round(st.mean([r["end_dist"] for r in ref if r["end_dist"] is not None]) or -1, 2),
                          within30=sum(1 for r in ref if r["end_dist"] is not None and r["end_dist"] <= 30)),
    )
    recs = context_window(bam)
    # collapse to mismatches per read against expected ref T throughout window
    per_read_bad = {}
    names_at_site = {r["name"] for r in prim}
    agg = {}
    for name, pos, base, bq in recs:
        if name not in names_at_site:
            continue
        agg.setdefault(name, {})[pos] = (base, bq)
    for r in prim:
        wins = agg.get(r["name"], {})
        mism = [(p, b, q) for p, (b, q) in wins.items() if b is not None and b != "T"]
        # also gaps: positions with no base
        gaps = sorted(p for p in range(POS0-10, POS0+11) if p not in wins)
        r["win_mismatches"] = sorted(mism)
        r["win_gaps_near"] = gaps
    report[tag + "_prim_ctx"] = [
        {k: r[k] for k in ("name", "base", "bq", "mapq", "rev", "nm", "start", "win_mismatches", "win_gaps_near", "end_dist")}
        for r in prim]
    bam.close()

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0013/VAR0013_extra.json"
with open(out, "w") as fh:
    json.dump(report, fh, indent=1, default=str)

# console summary
for tag in ("tumor", "normal"):
    d = report[tag]
    print(f"== {tag}: ref={len([r for r in report[tag]['all_reads'] if r['base']=='T'])} alt={len(d['alt_detail'])} other={len(d['other_detail'])}")
    print("  ref NM dist:", d["ref_nm"])
    for r in d["alt_detail"]:
        print("  ALT read:", {k: r[k] for k in ('name', 'base', 'bq', 'mapq', 'rev', 'nm', 'sclip', 'start', 'mate_start', 'end_dist')})
    for r in d["other_detail"]:
        print("  OTHER read:", {k: r[k] for k in ('name', 'base', 'bq', 'mapq', 'rev', 'nm', 'start')})
    ctx = report[tag + "_prim_ctx"]
    print("  contexts (win +/-10):")
    for r in ctx:
        print("   ", {k: r[k] for k in ('name', 'base', 'bq', 'mapq', 'rev', 'nm', 'win_mismatches', 'win_gaps_near')})