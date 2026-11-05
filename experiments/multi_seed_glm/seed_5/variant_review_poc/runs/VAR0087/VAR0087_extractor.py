#!/usr/bin/env python
"""Custom extended read-level analysis for VAR0087 chr3:75808337 G>A.

Changes vs the shared extractor (extract_pileup_features.py):
  * NM stats for REF reads (same pileup call) so alt-vs-ref mismatch burden is comparable.
  * MD tag parsing: full mismatch pattern (offsets) for every alt read, to see whether
    alt reads carry a shared scattered-mismatch signature (paralog / misalignment)
    or look locally clean, plus indel ops within 30bp from CIGAR.
  * One single windowed pileup (POS1-45 .. POS1+45) => base counts at every flanking
    column (remote BAM: repeated pileup seeks fail, so a single pass is required).
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 75808337, "G", "A"
POS0 = POS1 - 1
W = 45


def md_mismatches(aln):
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    out = []
    if md is None:
        return out, None
    i, num = 0, ""
    for c in md:
        if c.isdigit():
            num += c
        else:
            i += int(num) if num else 0
            num = ""
            if c == "$" or c == "*":
                continue
            if c.islower():
                i += 1
            elif c in "ACGTacgt":
                out.append(i)
    return out, md


def indel_near(aln, span=W):
    n = 0
    refpos = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op == 1:
            if POS1 - span <= refpos <= POS1 + span:
                n += l
        elif op in (2, 3):
            if refpos + l - 1 >= POS1 - span and refpos <= POS1 + span:
                n += l
            refpos += l
        elif op in (0, 7, 8):
            refpos += l
    return n


def window_pass(bam):
    """One pileup over the window. Returns per-column counts + detailed rows at locus."""
    columns = {}
    locus_rows = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        a = r = 0
        depth = 0
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            depth += 1
            if b == ALT:
                a += 1
            elif b == REF:
                r += 1
            if p == POS1:
                locus_rows.append((aln, qpos, b))
        columns[p] = dict(depth=depth, alt=a, ref=r)
    return columns, locus_rows


def analyze(bam, label):
    columns, rows = window_pass(bam)
    ref_r = [x for x in rows if x[2] == REF]
    alt_r = [(a, q, b) for (a, q, b) in rows if b == ALT]
    oth = len(rows) - len(ref_r) - len(alt_r)

    def nm_of(a):
        try:
            return int(a.get_tag("NM"))
        except (KeyError, ValueError):
            return None

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                    min=float(min(v)), max=float(max(v)))
    out = dict(sample=label, depth=len(rows), alt=len(alt_r), ref=len(ref_r), other=oth,
               ref_nm=agg([nm_of(a) for a, _, _ in ref_r]), alt_nm=agg([nm_of(a) for a, _, _ in alt_r]),
               ref_mapq=agg([int(a.mapping_quality) for a, _, _ in ref_r]),
               alt_mapq=agg([int(a.mapping_quality) for a, _, _ in alt_r]),
               alt_indel_within45bp=agg([indel_near(a) for a, _, _ in alt_r]),
               ref_indel_within45bp=agg([indel_near(a) for a, _, _ in ref_r]))
    out["alt_read_detail"] = [dict(mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                                   nm=nm_of(a), qpos=q, readlen=a.query_length,
                                   md=md_mismatches(a)[1],
                                   md_mis_offsets=md_mismatches(a)[0],
                                   ref_start=int(a.reference_start),
                                   frag=len({int(a.reference_start)})) for a, q, x in rows if x == ALT]
    # flanking columns where alt reads disagree en masse: show alt/ref at +/- positions
    ctx = []
    for p in sorted(columns):
        if p == POS1 or columns[p]["depth"] < 5:
            continue
        if columns[p]["alt"] > 0 and columns[p]["alt"] >= 0.2 * len(alt_r):
            ctx.append(dict(pos=p, delta=p - POS1, alt=columns[p]["alt"], ref=columns[p]["ref"],
                            depth=columns[p]["depth"]))
    out["columns_with_alt_support"] = ctx[:30]
    out["min_depth_window"] = min(c["depth"] for c in columns.values())
    out["max_depth_window"] = max(c["depth"] for c in columns.values())
    return out


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
report = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              tumor=analyze(bt, "tumor"), normal=analyze(bn, "normal"))
bt.close(); bn.close()
out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json")
with open(out_path, "w") as fh:
    json.dump(report, fh, indent=2)

for s in ("tumor", "normal"):
    d = report[s]
    print(f"[{s}] depth={d['depth']} alt={d['alt']} ref={d['ref']} other={d['other']}")
    print(f"  NM  ref {d['ref_nm']}  alt {d['alt_nm']}")
    print(f"  MQ  ref med {d['ref_mapq']['median']} alt med {d['alt_mapq']['median']} alt min {d['alt_mapq']['min']}")
    print(f"  indels within 45bp: alt {d['alt_indel_within45bp']} ref {d['ref_indel_within45bp']}")
    for x in d["alt_read_detail"]:
        print(f"   alt-read mapq={x['mapq']} rev={x['rev']} nm={x['nm']} qpos={x['qpos']}/len{x['readlen']} md={x['md']} start={x['ref_start']}")
    print("  flank columns with alt support:", d["columns_with_alt_support"][:15])
print("full:", out_path)