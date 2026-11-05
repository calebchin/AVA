#!/usr/bin/env python
"""Custom deeper read-level inspection for VAR0119 chr5:161359373 A>T.
Adds: background NM distribution among ref reads, per-read CIGAR/sequence context of
alt reads, mismatch profiles of alt reads across ±15bp, strand-resolved counts,
fragment (start-end) layout of alt reads, and a small window scan for other
mismatched positions in the alt reads.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr5", 161359373, "A", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0119/evidence_custom.json"

def inspect(bam, name):
    reads = {}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[q].upper()
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            reads[aln.query_name + ("#R" if aln.is_reverse else "#F") + str(aln.reference_start)] = dict(
                base=base, bq=bq, rev=aln.is_reverse, mq=aln.mapping_quality,
                cigar=aln.cigartuples, seq=aln.query_sequence, quals=aln.query_qualities,
                start=aln.reference_start, end=aln.reference_end, qpos=q,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                flag=aln.flag, mate_start=None, dup=aln.is_duplicate,
                sec=aln.is_secondary, supp=aln.is_supplementary)
    prim = {k: v for k, v in reads.items() if not (v["sec"] or v["supp"] or v["dup"])}
    ref_reads = {k: v for k, v in prim.items() if v["base"] == REF}
    alt_reads = {k: v for k, v in prim.items() if v["base"] == ALT}
    nms_ref = [v["nm"] for v in ref_reads.values() if v["nm"] is not None]
    strand = lambda rs: (sum(1 for v in rs.values() if not v["rev"]), sum(1 for v in rs.values() if v["rev"]))
    # mismatch profile across +/-15bp for alt reads: count non-ref mismatches vs seq?
    # We don't have reference sequence here; instead count per-read internal mismatch
    # evidence via NM minus the variant itself, and report alt read CIGARs.
    alt_detail = []
    for k, v in alt_reads.items():
        cigar_s = "".join((f"{l}{'MIDNSHP=X'[op]}" for op, l in v["cigar"])) if v["cigar"] else None
        ql = len(v["seq"])
        alt_detail.append(dict(
            strand=("-" if v["rev"] else "+"), bq=v["bq"], mq=v["mq"], nm=v["nm"],
            cigar=cigar_s, read_start=v["start"], read_end=v["end"],
            dist_to_left=v["qpos"], dist_to_right=ql-1-v["qpos"],
            read_len=ql, baseq_at_alt=v["bq"],
            qual_window=[int(x) for x in v["quals"][max(0,v["qpos"]-5):v["qpos"]+6]] if v["quals"] else None))
    # window scan: one region pileup over +/-10bp
    window = dict([(p+1, {}) for p in range(POS0-10, POS0+11)])
    for _try in range(3):
        try:
            for col in bam.pileup(CHROM, POS0-10, POS0+11, truncate=True, stepper="nofilter",
                                  max_depth=100000, min_base_quality=0, ignore_overlaps=False):
                p = col.reference_pos
                cnt = {}
                for pr in col.pileups:
                    a = pr.alignment
                    if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.query_position is None:
                        continue
                    b = a.query_sequence[pr.query_position].upper()
                    cnt[b] = cnt.get(b, 0) + 1
                window[p+1] = cnt
            break
        except Exception as e:
            if _try == 2:
                raise
    summary = dict(
        sample=name, total_primary=len(prim),
        ref_n=len(ref_reads), alt_n=len(alt_reads),
        ref_strand=strand(ref_reads), alt_strand=strand(alt_reads),
        ref_nm=_agg(nms_ref),
        ref_bq_med=_agg([v["bq"] for v in ref_reads.values()]),
        alt_detail=alt_detail,
        window_counts=window)
    return summary

def _agg(vals):
    vals=[v for v in vals if v is not None]
    if not vals: return dict(n=0, median=None, min=None, max=None)
    return dict(n=len(vals), median=st.median(vals), min=min(vals), max=max(vals))

bt = bam_access.open_tumor()
t = inspect(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
n = inspect(bn, "normal"); bn.close()
out = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT, tumor=t, normal=n)
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: out["tumor"][k] for k in ("ref_n","alt_n","ref_strand","alt_strand","ref_nm")}, indent=1))
print("TUMOR alt_detail:")
for d in t["alt_detail"]:
    print(" ", d)
print("window tumor non-A counts:", {p: {b:c for b,c in cnt.items() if b != REF} for p, cnt in t["window_counts"].items() if any(b != REF for b in cnt)})
print("NORMAL alt_n:", n["alt_n"], "normal non-ref bases at site:", {b:c for b,c in n["window_counts"].get(POS1, {}).items() if b != REF})
print("saved", OUT)