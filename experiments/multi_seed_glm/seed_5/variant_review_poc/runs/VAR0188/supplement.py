#!/usr/bin/env python
"""Supplementary read-level views for VAR0188 (my own copy; not the shared script).
Adds: ref-read NM baseline, per-strand NM/quality detail, alt evidence in a +/-11bp
window (context misalignment check), and mate-position check for alt reads."""
import os, sys, json, statistics as st
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1 = "chr19", 21756072
POS0 = POS1 - 1
REF, ALT = "G", "A"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam, chrom, pos0):
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             is_rev=aln.is_reverse, nm=nm,
                             sc=softclip_len(aln),
                             dup=aln.is_duplicate, sec=aln.is_secondary,
                             supp=aln.is_supplementary, qcfail=aln.is_qcfail,
                             start=int(aln.reference_start),
                             mate=aln.next_reference_start,
                             qpos=qpos, qlen=aln.query_length))
    return rows


out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = collect(bam, CHROM, POS0)
    bam.close()
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"]) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    # ref NM baseline per strand
    ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
    ref_nm_fwd = [r["nm"] for r in ref_r if not r["is_rev"] and r["nm"] is not None]
    ref_nm_rev = [r["nm"] for r in ref_r if r["is_rev"] and r["nm"] is not None]
    out[name] = dict(
        prim=len(prim), ref=len(ref_r), alt=len(alt_r),
        ref_nm_median=(st.median(ref_nm) if ref_nm else None),
        ref_nm_mean=round(st.mean(ref_nm), 2) if ref_nm else None,
        ref_nm_max=max(ref_nm) if ref_nm else None,
        ref_nm_fwd_median=(st.median(ref_nm_fwd) if ref_nm_fwd else None),
        ref_nm_rev_median=(st.median(ref_nm_rev) if ref_nm_rev else None),
        ref_bq_ge30_gt_frac=round(sum(1 for r in ref_r if r["bq"] is not None and r["bq"] >= 30) / len(ref_r), 3) if ref_r else None,
        alt_table=[dict(strand="-" if r["is_rev"] else "+", bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                        qpos=r["qpos"], qlen=r["qlen"], enddist=(min(r["qpos"], r["qlen"]-1-r["qpos"]) if r["qpos"] is not None else None),
                        start=r["start"], mate=r["mate"], fwd_start=r["start"] == r["mate"]) for r in alt_r],
    )

# window context: alt-allele (A) pileup across +/- 11 bp in tumor (strand split),
# to see if A-support is a read-position artifact or locus-specific
bam = bam_access.open_tumor()
win = {}
for p in range(POS0 - 11, POS0 + 12):
    rows = collect(bam, CHROM, p)
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"]) and r["base"] is not None]
    fwd = sum(1 for r in prim if r["base"] == ALT)
    rev = sum(1 for r in prim if r["base"] == ALT and r["is_rev"])
    tot = sum(1 for r in prim if r["base"] == REF)
    if fwd + rev:
        w = dict(depth=len(prim), altA=fwd + rev, altA_fwd=fwd, altA_rev=rev, ref=tot,
                 altVAF=round((fwd + rev) / len(prim), 3))
        bq = [r["bq"] for r in prim if r["base"] == ALT]
        w["altBQ_med"] = st.median(bq) if bq else None
        win[f"chr19:{p+1}"] = w
bam.close()
out["tumor_window_A_counts"] = win

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0188/supplement.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: v for k, v in out.items() if k != "tumor_window_A_counts"}, indent=1))
print("window A>... (positions with any A):")
for k, v in win.items():
    print(f"  {k} depth={v['depth']} A={v['altA']} (f/r={v['altA_fwd']}/{v['altA_rev']}) refG={v['ref']} VAF={v['altVAF']} altBQmed={v['altBQ_med']}")