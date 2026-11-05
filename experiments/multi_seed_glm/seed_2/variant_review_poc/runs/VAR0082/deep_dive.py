#!/usr/bin/env python
"""Deep read-level view for VAR0082 chr9:32260558 A>C (custom copy, run in workdir).
Adds: read lengths & query offsets; ref-read NM/SB baselines; per-mismatch-type
counts (C>A signature vs others) and their end-bias, for alt AND ref reads;
template/QNAME overlap among alt reads; low-BQ 'other' bases in normal."""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 32260558, "A", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0082/deep.json"

COMPL = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

def collect(bam, name, flank=40):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(sample=name, qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                     mapq=aln.mapping_quality, start=aln.reference_start,
                     cigar=aln.cigarstring, flag=aln.flag, mate_start=aln.next_reference_start,
                     duplicate=aln.is_duplicate, secondary=aln.is_secondary, supp=aln.is_supplementary,
                     qpos=qpos, base=None, bq=None, qlen=(aln.infer_read_length() or aln.query_length))
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                r["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            rows.append(r)
            # fetch the whole read + CIGAR-aligned mismatches over +/- flank for context
            seq = aln.query_sequence
            if seq is None or aln.cigartuples is None:
                continue
            # aligned pairs
            pairs = []
            try:
                for qp, rp, b, rb in aln.get_aligned_pairs(with_seq=True):
                    if qp is None:
                        continue
                    pairs.append((qp, rp, b, rb))
            except Exception as e:
                pairs = []
            r["pairs_n"] = len(pairs)
            # mismatch census across whole read: type, BQ, dist to read end, read strand observed base
            mm = []
            for qp, rp, b, rb in pairs:
                if b is None or rb is None:
                    continue
                bU = b.upper()
                if bU in "ACGT":
                    # reference-base expectation aligned to read; read observed base
                    rbU = bU  # from with_seq (reference, upper)
                    # get observed read base
                    obs = seq[qp].upper()
                    if obs != rbU:
                        dist_end = min(qp, (r["qlen"] or len(seq)) - 1 - qp)
                        bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                        mm.append(dict(refbase=rbU, obs=obs, qp=qp, rp=rp, bq=bq, dist_end=dist_end))
            r["mismatches"] = mm
    return rows

def summarize(rows, name):
    prim = [r for r in rows if not (r["secondary"] or r["supp"] or r["duplicate"]) and r["qpos"] is not None]
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    out = dict(sample=name, prim=len(prim), ref=len(ref), alt=len(alt), other=len(oth),
               qlens=sorted({r["qlen"] for r in prim}),
               alt_offsets=[(r["qname"], r["strand"], ((r["qpos"] if r["strand"]=="+" else (r["qlen"]-1-r["qpos"]))), r["qpos"], r["qlen"], r["bq"], r["mapq"], r["start"]) for r in alt],
               qnames_alt=[r["qname"] for r in alt],
               starts_alt=sorted({r["start"] for r in alt}),
               mate_starts_alt=[r["mate_start"] for r in alt],
               ref_fwd=sum(1 for r in ref if r["strand"]=="+"), ref_rev=sum(1 for r in ref if r["strand"]=="-"),
               ref_nm=st.median([sum(1 for m in r["mismatches"]) for r in ref]) if ref else None,
               ref_nm_all=[sum(1 for m in r["mismatches"]) for r in ref])
    # mismatch census: read-strand-observed ref->obs type, split by end distance
    def census(rs):
        tot = {}
        endc = {}
        ca_other_end = []
        for r in rs:
            refread = r["strand"] == "-"
            for m in r["mismatches"]:
                obs = COMPL.get(m["obs"], m["obs"]) if refread else m["obs"]
                rbase = COMPL.get(m["refbase"], m["refbase"]) if refread else m["refbase"]
                t = f"{rbase}>{obs}"
                tot[t] = tot.get(t, 0) + 1
                if t == f"{'A' if False else 'C'}>A": pass
                if m["dist_end"] <= 15:
                    endc[t] = endc.get(t, 0) + 1
                if t == "C>A":
                    ca_other_end.append(dict(d=m["dist_end"], bq=m["bq"], strand=r["strand"]))
        return tot, endc, ca_other_end
    out["ref_mm_types"], out["ref_mm_near_end_types"], out["ref_CA_list"] = census(ref)
    out["alt_mm_types"], out["alt_mm_near_end_types"], out["alt_CA_list"] = census(alt)
    return out

resp = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = collect(bam, name)
    resp[name] = summarize(rows, name)
    resp[name + "_rows"] = [{k: v for k, v in r.items() if k != "mismatches"} | {"n_mm": len(r["mismatches"]),
                            "mm_brief": [(m["refbase"], m["obs"], m["dist_end"], m["bq"]) for m in r["mismatches"]][:40]}
                           for r in rows if not (r["secondary"] or r["supp"] or r["duplicate"])]
    bam.close()

with open(OUT, "w") as f:
    json.dump(resp, f, indent=2, default=str)

# console summary
for name in ("tumor", "normal"):
    s = resp[name]
    print(f"== {name}: prim={s['prim']} ref={s['ref']} alt={s['alt']} other={s['other']} qlens={s['qlens']}")
    print("   alt_offs(qname,strand,offset_from_read_start,qpos,qlen,bq,mapq,start):", s["alt_offsets"])
    print("   alt_qnames:", s["qnames_alt"], "alt_starts:", s["starts_alt"], "mate_starts:", s["mate_starts_alt"])
    print("   ref strand f/r:", s["ref_fwd"], "/", s["ref_rev"], " ref median n_mismatch/read:", s["ref_nm"], " ref nm list:", s["ref_nm_all"])
    print("   ref mm types:", s["ref_mm_types"], " near-end15:", s["ref_mm_near_end_types"])
    print("   alt mm types:", s["alt_mm_types"], " near-end15:", s["alt_mm_near_end_types"])
    print("   ref C>A details:", s["ref_CA_list"])
    print("   alt C>A details:", s["alt_CA_list"])