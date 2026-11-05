#!/usr/bin/env python
"""VAR0294 extension of extract_pileup_features.py (copied, then modified).

Modifications vs the shared script (extract_pileup_features.py):
  * for alt reads AND ref reads, walk get_aligned_pairs(with_seq=True) from the
    MD tag and record every mismatch: its offset relative to the variant and,
    critically, its distance (bp along the read) from the read end nearest the
    variant base -> shows whether alt-read mismatches cluster in the SAME
    terminal window as the variant (end-sequencing-error signature)
  * NM / terminal-window mismatch burden of REF reads as a background baseline
  * alt-read query names + read1/read2 roles, so the two reads sharing a
    fragment start can be recognized as mates of one fragment (overlap pair)
  * local base context (pos-2..+2) from ref reads
Everything else reflects the shared extractor unchanged.
"""
import json, statistics as st
from collections import Counter
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr22", 24192915, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0294/evidence_ext.json"


def softclip(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            qlen = a.query_length or len(a.query_sequence)
            rows.append(dict(base=a.query_sequence[qp].upper(),
                             bq=int(a.query_qualities[qp]) if a.query_qualities is not None else None,
                             mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                             end_dist=min(qp, qlen - 1 - qp), qp=qp, qlen=qlen,
                             nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                             sc=softclip(a), dup=a.is_duplicate, sec=a.is_secondary,
                             supp=a.is_supplementary, qcfail=a.is_qcfail,
                             start=int(a.reference_start), qname=a.query_name,
                             read1=a.is_read1, read2=a.is_read2, a=a))
    return rows


def mismatches(a):
    """[(ref_pos_rel_var, query_index), ...] for every query/ref disagreement.
    get_aligned_pairs(with_seq=True) yields (query_pos, ref_pos, ref_base), so the
    FIRST element is the query position and the SECOND is the reference position.
    query_index is None for deletions/skips. Requires MD tag for with_seq."""
    out = []
    for qpos, rpos, rch in a.get_aligned_pairs(with_seq=True):
        if qpos is None or rch is None:
            continue  # insertion (query None) or MD-tag gap (ref None)
        qbase = a.query_sequence[qpos].upper() if (a.query_sequence is not None and 0 <= qpos < len(a.query_sequence)) else None
        if qbase is None or qbase != rch.upper():
            out.append((rpos - POS0, qpos))
    return out


report = {}

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    rows = collect(bam)
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]

    # per-read mismatch landscape
    def detail(r):
        mm = mismatches(r["a"])
        qlen = r["qlen"]
        var_edge = min(r["qp"], qlen - 1 - r["qp"])
        edge_dists = sorted(min(q, qlen - 1 - q) for _, q in mm if q is not None)
        near_var_edge = sum(1 for d in edge_dists if abs(d - var_edge) <= 12)
        return dict(
            qname=r["qname"], start=r["start"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"],
            nm=r["nm"], n_mm=len(mm), n_deletion_or_skip=sum(1 for _, q in mm if q is None),
            var_edge_dist=var_edge, read_len=qlen,
            mm_edge_dists=edge_dists,
            mm_within_var_edge_window=near_var_edge,
            mismatch_offsets_rel_var=sorted(p for p, q in mm if p != 0),
            mate=("read1" if r["read1"] else "read2" if r["read2"] else "?"),
        )

    alt_detail = [detail(r) for r in alt_r]

    # ref baseline: NM and terminal-window mismatch burden
    ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
    ref_local = []
    for r in ref_r:
        mm = mismatches(r["a"])
        var_edge = min(r["qp"], r["qlen"] - 1 - r["qp"])
        ref_local.append(sum(1 for _, q in mm if q is not None
                             and min(q, r["qlen"] - 1 - q) <= var_edge + 12))
    ref_local.append if False else None  # no-op

    # same-start grouping among alt reads
    starts = {}
    for r in alt_r:
        starts.setdefault(r["start"], []).append(
            dict(qname=r["qname"], mate=("read1" if r["read1"] else "read2" if r["read2"] else "?"),
                 rev=r["rev"], mapq=r["mapq"], bq=r["bq"]))

    # local context from ref reads, offsets -2..+2
    ctx = []
    for col in bam.pileup(CHROM, POS0 - 2, POS0 + 3, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        c = Counter((pr.alignment.query_sequence[pr.query_position].upper()
                     if pr.query_position is not None else "-")
                    for pr in col.pileups)
        ctx.append(dict(offset=col.reference_pos - POS0, top=c.most_common(4),
                        depth=sum(c.values())))
    bam.close()

    report[sample] = dict(
        primary_depth=len(prim), ref=len(ref_r), alt=len(alt_r),
        alt_read_detail=alt_detail,
        ref_nm=dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                    median=st.median(ref_nm) if ref_nm else None,
                    min=min(ref_nm) if ref_nm else None, max=max(ref_nm) if ref_nm else None),
        ref_mm_near_var_edge_mean=round(st.mean(ref_local), 3) if ref_local else None,
        ref_mm_near_var_edge_nonzero=sum(1 for x in ref_local if x > 0),
        n_ref_reads=len(ref_local),
        alt_starts={str(k): v for k, v in starts.items()},
        context=ctx,
        any_base_counts=Counter(r["base"] for r in rows).most_common(),
    )

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))