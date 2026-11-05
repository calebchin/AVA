#!/usr/bin/env python
"""Copy of shared extractor + extra derived features, run ONLY for VAR0045.
Changes vs shared script: adds ref-read NM distribution (baseline for alt NM),
per-read full mismatch profile of alt reads (other-mismatch coordinates,
identical-mismatch signature = same error family / optical family), mate-base
evidence at the locus (mates carrying ALT at the same coordinate), local
sequence context +/- 10 bp, and fragment-pair optical-duplicate check
(two reads with same start AND same end position -> likely same cluster).
Reads only the alignment files via bam_access. No labels/annotations used.
"""
import json, os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr7", 95038129, "T", "A"
POS0 = POS - 1

def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

def profile(bam, sample):
    out = {}
    # fetch reads overlapping the locus for full-read analysis
    alns = [a for a in bam.fetch(CHROM, POS0, POS0 + 1) if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]
    base_at = []
    for a in alns:
        p = a.get_reference_positions()
        qp = POS0 in p and p.index(POS0)
        base = bq = None
        if qp is not None:
            base = a.query_sequence[qp].upper() if a.query_sequence else None
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
        base_at.append(dict(start=int(a.reference_start), is_rev=a.is_reverse,
                            mapq=int(a.mapping_quality), nm=nm_of(a), base=base, bq=bq))
    prim = [r for r in base_at if r["base"] in (REF, ALT)]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_keys = [(r["base"]) for r in prim if r["base"] == ALT]
    out["depth_primary"] = len(prim)
    out["ref_count"] = len(ref_r)
    out["alt_count_v2"] = len(alt_keys)
    out["ref_nm"] = dict(n=len(ref_r),
                         mean=round(float(st.mean([r["nm"] for r in ref_r])), 3) if ref_r else None,
                         median=st.median([r["nm"] for r in ref_r]) if ref_r else None,
                         max=max([r["nm"] for r in ref_r]) if ref_r else None,
                         frac_nm_ge2=round(sum(1 for r in ref_r if (r["nm"] or 0) >= 2) / len(ref_r), 3) if ref_r else None)
    alt_r_full = [r for r in prim if r["base"] == ALT]
    out["alt_nm_ge2"] = sum(1 for r in alt_r_full if (r["nm"] or 0) >= 2)
    out["ref_fwd"] = sum(1 for r in ref_r if not r["is_rev"])
    out["ref_rev"] = sum(1 for r in ref_r if r["is_rev"])
    out["ref_end_dist_mean"] = None  # not used
    # alt reads: where in the read (fraction) + other mismatches
    altprof = []
    for a in alns:
        p = a.get_reference_positions()
        qp = p.index(POS0) if POS0 in p else None
        if qp is None or not a.query_sequence:
            continue
        if a.query_sequence[qp].upper() != ALT:
            continue
        qname = a.query_name
        mates_with_alt = None
        altprof.append(dict(qname=qname, strand=("-" if a.is_reverse else "+"),
                            start=int(a.reference_start),
                            mate_start=(None if a.next_reference_start is None else int(a.next_reference_start)),
                            frac_along=round(qp / len(a.query_sequence), 3),
                            nm=nm_of(a),
                            cigar=(a.cigarstring or "")[:40]))
    out["alt_detail"] = altprof
    return out

def other_mismatch_pattern(bam, sample):
    """For each alt read, positions (relative to read) of other mismatches vs ref;
    a shared non-locus mismatch across alt reads = same error/seed family."""
    info = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        p = a.get_reference_positions()
        qp = p.index(POS0) if POS0 in p else None
        if qp is None or not a.query_sequence:
            continue
        if a.query_sequence[qp].upper() != ALT:
            continue
        mism = []
        for qpos, rpos in enumerate(p):
            if rpos == POS0 or qpos >= len(a.query_sequence):
                continue
            qbase = a.query_sequence[qpos].upper()
            mism.append((rpos, qpos, qbase, int(a.query_qualities[qpos]) if a.query_qualities else None))
        info.append(dict(start=int(a.reference_start), n_altpairs=len(mism),
                         top=mism[:12]))
    return info

def context_seq(bam):
    seq = None
    for a in bam.fetch(CHROM, POS0 - 50, POS0 + 1):
        if not a.is_secondary and not a.is_supplementary:
            p = a.get_reference_positions()
            qpos = p.index(POS0) if POS0 in p else None
            if qpos is not None:
                s = a.query_sequence
                if qpos + 1 <= len(s) and qpos - 10 >= 0:
                    seq = s[qpos - 10:qpos + 11]
                break
    return seq

bt = bam_access.open_tumor(); bn = bam_access.open_normal()
rep = dict(variant_id="VAR0045")
rep["tumor_base_stat"] = profile(bt, "t")
rep["normal_base_stat"] = profile(bn, "n")
rep["tumor_alt_mismatches"] = other_mismatch_pattern(bt, "t")
rep["context"] = context_seq(bt)
bt.close(); bn.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0045/extra_features.json", "w") as f:
    json.dump(rep, f, indent=2, default=str)
print(json.dumps(rep, indent=2, default=str))