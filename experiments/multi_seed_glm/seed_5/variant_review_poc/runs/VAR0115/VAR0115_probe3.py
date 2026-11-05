#!/usr/bin/env python
"""Probe 3: AS/XS/mate diagnostics for VAR0115 alt reads vs matched ref reads."""
import sys, collections, json, os
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr19", 55767455
POS0 = POS1 - 1

def at_pos(a):
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            return qp
    return None

def grab(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qp = at_pos(a)
            if qp is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qp].upper()
            tags = {}
            for t in ("AS", "XS", "XA", "SA", "NH", "HI", "ZH"):
                if a.has_tag(t):
                    tags[t] = a.get_tag(t)
            rows.append(dict(name=a.query_name, base=base, mq=int(a.mapping_quality),
                             len=a.query_length or len(a.query_sequence),
                             start=int(a.reference_start), strand=("-" if a.is_reverse else "+"),
                             xs_locus=(a.get_tag("XS") if a.has_tag("XS") else None),
                             tags=tags,
                             sec=self_secondary(a)))
    return rows

def self_secondary(a):
    pass
    return None

def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = grab(bam)
        bam.close()
        # summarize AS/XS by base
        for b in sorted(set(r["base"] for r in rows)):
            rs = [r for r in rows if r["base"] == b]
            gaps = [r["tags"]["AS"] - r["tags"]["XS"] for r in rs if "AS" in r["tags"] and "XS" in r["tags"]]
            nh = collections.Counter(str(r["tags"].get("NH")) for r in rs)
            mq = collections.Counter(r["mq"] for r in rs)
            print(f"--- {name} base {b}: n={len(rs)} NH={dict(nh)} as_minus_xs_min={min(gaps) if gaps else None} as_minus_xs_med={sorted(gaps)[len(gaps)//2] if gaps else None} mq_hist={dict(sorted(mq.items()))}")
        # show per-read AS/XS for low-MQ refs and all alts
        print(f"  {name} alt/other reads:")
        for r in rows:
            if r["base"] != "T":
                print("   ", r["name"], r["base"], "mq", r["mq"], "tags", r["tags"])
        lows = [r for r in rows if r["base"] == "T" and r["mq"] < 35]
        print(f"  {name} low-MQ ref reads (mq<35):")
        for r in lows:
            print("   ", r["name"], "mq", r["mq"], "tags", r["tags"], "start", r["start"], "len", r["len"])
        out[name] = rows
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe3_features.json"), "w") as f:
        json.dump(out, f, indent=1)

if __name__ == "__main__":
    main()