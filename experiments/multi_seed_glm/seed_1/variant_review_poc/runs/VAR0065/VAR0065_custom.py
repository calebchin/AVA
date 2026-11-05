#!/usr/bin/env python
"""Custom extra read-level views for VAR0065 (chr1:12700623 G>T).
Derives features the stock extractor does not: ref-read NM baseline,
per-alt-read cycle/error context, the identity of 'other' bases,
flanking-base quality on alt reads, and local sequence context."""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 12700623, "G", "T"
POS0 = POS1 - 1
FLANK = 10  # bp window around site for local context

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(
                name=aln.query_name,
                base=(aln.query_sequence[qpos].upper() if qpos is not None and aln.query_sequence else None),
                bq=(int(aln.query_qualities[qpos]) if qpos is not None and aln.query_qualities is not None else None),
                qpos=qpos,
                qlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)),
                rev=aln.is_reverse, mapq=aln.mapping_quality,
                ref_start=int(aln.reference_start),
                read1=aln.is_read1, read2=aln.is_read2,
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                cig=aln.cigartuples,
            )
            rows.append(r)
    return rows

def detail(reads, name, bam):
    prim = [r for r in reads if not r["sec"] and not r["supp"] and not r["dup"]
            and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]
    out = {"sample": name, "n_ref": len(ref_r), "n_alt": len(alt_r), "n_other": len(oth_r)}
    out["ref_nm"] = sorted(r["nm"] for r in ref_r)
    out["ref_nm_mean"] = round(st.mean([r["nm"] for r in ref_r]), 2) if ref_r else None
    out["other_bases"] = [(r["base"], r["bq"], r["mapq"], r["read1"]) for r in oth_r]
    # per-alt-read: cycle context + neighbor-quality summary over same read
    tbl = []
    for r in alt_r:
        # locate read in bam to inspect flanking bases
        fq = []
        try:
            for aln in bam.fetch(CHROM, r["ref_start"], r["ref_start"] + r["qlen"] + 5):
                if aln.query_name == r["name"] and not aln.is_secondary and not aln.is_supplementary:
                    seq = aln.query_sequence
                    qual = aln.query_qualities
                    # map ref pos -> qpos for primary alignment
                    ref2q = {}
                    rp = aln.reference_start
                    qp = 0
                    for op, l in (aln.cigartuples or []):
                        if op in (0, 7, 8):
                            for k in range(l):
                                ref2q[rp + k] = qp + k
                            rp += l; qp += l
                        elif op == 1:
                            qp += l
                        elif op == 2 or op == 3:
                            rp += l
                        elif op == 4:
                            qp += l
                    for d in range(-FLANK, FLANK + 1):
                        p = POS0 + d
                        if p in ref2q:
                            q = ref2q[p]
                            fq.append(dict(dp=d, base=seq[q].upper(),
                                           bq=int(qual[q]) if qual else None,
                                           ref_ref=("T" if d == 0 else None)))
                    break
        except Exception as e:
            fq = [{"err": str(e)}]
        mism = [x for x in fq if x.get("base") and x["dp"] != 0 and x["bq"] is not None and x["bq"] > 15]
        tbl.append(dict(
            strand=("-" if r["rev"] else "+"), cycle=(r["qpos"] + 1),
            end_dist_from=("left" if r["qpos"] is not None and (r["qlen"] - 1 - r["qpos"]) > r["qpos"] else "right"),
            qlen=r["qlen"], bq=r["bq"], mapq=r["mapq"], read1=r["read1"], ref_start=r["ref_start"],
            nm=r["nm"],
            flank_mism_gt15=[(x["dp"], x["base"]) for x in mism],
            flank_bq_min=min([x["bq"] for x in fq if x["bq"] is not None and abs(x["dp"]) <= 5], default=None),
        ))
    out["alt_read_detail"] = tbl
    return out

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    tt = collect(bt); nn = collect(bn)
    res = {"tumor": detail(tt, "tumor", bt), "normal": detail(nn, "normal", bn)}
    # local reference sequence context (10bp window) from tumor reads' consensus
    ctx = []
    for r in tt:
        if r["base"] == REF:
            pass
    bt.close(); bn.close()
    print(json.dumps(res, indent=2, default=str))

if __name__ == "__main__":
    main()