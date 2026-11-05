#!/usr/bin/env python
"""Probe 2 for VAR0115: mismatch profile by MAPQ bucket; per-position base composition;
mismatch clustering check."""
import json, os, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr19", 55767455
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe2_features.json")

def aligned_pairs_map(a):
    return {rp: qp for qp, rp in a.get_aligned_pairs(matches_only=True)}

def md_profile(a):
    """Dict: list of (refpos1, refbase, qbase, qqual) mismatches for the read; None if no MD."""
    try:
        md = a.get_tag("MD")
    except KeyError:
        return None
    rmap = aligned_pairs_map(a)
    out = []
    i, refpos, run = 0, a.reference_start, 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            run = run * 10 + int(c); i += 1; continue
        if c == "^":
            i += 1
            while i < len(md) and md[i].isalpha():
                refpos += 1; i += 1
            continue
        # letters
        while i < len(md) and (not md[i].isdigit()) and md[i] != "^":
            c = md[i]
            if run:
                refpos += run; run = 0
            qp = rmap.get(refpos)
            qb = a.query_sequence[qp].upper() if qp is not None and a.query_sequence else "DEL"
            q_ = int(a.query_qualities[qp]) if qp is not None and a.query_qualities is not None else None
            out.append(dict(refpos=refpos + 1, ref=c, query=qb, qual=q_))
            refpos += 1
            i += 1
        run = 0
    return out

def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        reads = [pr.alignment for pr in col.pileups
                 if not pr.alignment.is_secondary and not pr.alignment.is_supplementary
                 and not pr.alignment.is_duplicate]
    rows = []
    for a in reads:
        qp = None
        for q_, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qp = q_; break
        if qp is None or a.query_sequence is None or a.query_qualities is None:
            continue
        base = a.query_sequence[qp].upper()
        bq = int(a.query_qualities[qp])
        mm = md_profile(a)
        # mismatches excluding our locus base
        other_mm = []
        if mm is not None:
            for e in mm:
                if e["refpos"] == POS1 and base == "T":
                    continue  # matching
                if e["refpos"] == POS1:
                    continue  # our locus handled separately
                other_mm.append(e)
        rows.append(dict(read_len=(a.query_length or len(a.query_sequence)),
                         mapq=int(a.mapping_quality), base=base, bq=bq,
                         strand=("-" if a.is_reverse else "+"), start=int(a.reference_start),
                         nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                         md_has=mm is not None, other_mm=other_mm, cigar=a.cigarstring,
                         insert=int(a.template_length),
                         mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None))
    return rows

def summarize(rows, name):
    out = {}
    # base composition at locus
    comp = collections.Counter(r["base"] for r in rows)
    out["base_comp"] = dict(comp)
    # MAPQ by base
    out["by_base"] = {b: dict(n=len([r for r in rows if r["base"] == b]),
                              mq_med=sorted([r["mapq"] for r in rows if r["base"] == b])[len([r for r in rows if r["base"] == b])//2] if comp[b] else None,
                              mq_hist=dict(sorted(collections.Counter(r["mapq"] for r in rows if r["base"] == b).items())),
                              readlen_med=sorted(r["read_len"] for r in rows if r["base"] == b)[len([r for r in rows if r["base"] == b])//2] if comp[b] else None,
                              bq_med=sorted(r["bq"] for r in rows if r["base"] == b)[len([r for r in rows if r["base"] == b])//2] if comp[b] else None)
                      for b in set(comp)}
    # mismatch burden by MAPQ bucket (all reads)
    buckets = {"mq<30": [r for r in rows if r["mapq"] < 30], "mq>=30": [r for r in rows if r["mapq"] >= 30]}
    out["mismatch_by_bucket"] = {}
    for k, rs in buckets.items():
        nmm = [len(r["other_mm"]) for r in rs]
        out["mismatch_by_bucket"][k] = dict(n=len(rs),
            nm_mean=(sum(r["nm"] for r in rs if r["nm"] is not None)/len(rs)) if rs and any(r["nm"] is not None for r in rs) else None,
            other_mm_mean=(sum(nmm)/len(nmm)) if nmm else None,
            frac_with_other_mm=round(sum(1 for n in nmm if n > 0)/len(nmm), 3) if nmm else None,
            mm_positions=collections.Counter(
                e["refpos"] for r in rs for e in r["other_mm"]).most_common(12))
    # per-position mismatch counts across +-15 window (all reads), to look for clusters
    pos_mm = collections.Counter()
    for r in rows:
        for e in r["other_mm"]:
            if POS1 - 15 <= e["refpos"] <= POS1 + 15:
                pos_mm[e["refpos"]] += 1
    out["mm_in_15bp_window"] = dict(sorted(pos_mm.items()))
    return out

def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = collect(bam)
        bam.close()
        out[name] = summarize(rows, name)
        out[name + "_rows"] = rows
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    for name in ("tumor", "normal"):
        s = out[name]
        print("===", name.upper(), "===")
        print("base comp:", s["base_comp"])
        for b, d in s["by_base"].items():
            print(f"  base {b}: n={d['n']} mq_med={d['mq_med']} mq_hist={d['mq_hist']} readlen_med={d['readlen_med']} bq_med={d['bq_med']}")
        print("mismatch by MQ bucket:")
        for k, v in s["mismatch_by_bucket"].items():
            print(f"  {k}: {v}")
    print("saved", OUT)

if __name__ == "__main__":
    main()