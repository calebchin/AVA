#!/usr/bin/env python
"""Additional read-level features for VAR0059 chr11:63614859 C>A (custom view)."""
import json, sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr11", 63614859, "C", "A"
POS0 = POS1 - 1
FLANK = 10  # window for neighboring mismatch check

out = {}

def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

def collect(bam, label):
    reads = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(
                qname=aln.query_name, rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality),
                nm=nm_of(aln), ref_start=int(aln.reference_start), cigar=aln.cigarstring,
                is_dup=aln.is_duplicate, is_sec=aln.is_secondary, is_supp=aln.is_supplementary,
                is_qcfail=aln.is_qcfail, mate_rev=aln.mate_is_reverse,
                seq=aln.query_sequence, quals=aln.query_qualities, qpos=qpos,
            )
            reads.append((rec, qpos))
    # primary only
    prim = [(r, q) for (r, q) in reads if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])]
    # baseline: reference-base reads NM + BQ at site
    ref_reads = [(r, q) for (r, q) in prim if q is not None and r["seq"] is not None and r["seq"][q].upper() == REF]
    nm_ref = [r["nm"] for r, _ in ref_reads if r["nm"] is not None]
    bq_ref = [int(r["quals"][q]) for r, q in ref_reads if r["quals"] is not None]
    alt_reads = [(r, q) for (r, q) in prim if q is not None and r["seq"][q].upper() == ALT]
    detail = []
    for r, q in alt_reads:
        qlen = len(r["seq"])
        # count non-reference mismatches (vs REF base at each aligned ref position)
        mm_positions = []
        for col2 in [None]:
            pass
        detail.append(dict(
            qname=r["qname"], rev=r["rev"], mapq=r["mapq"], nm=r["nm"],
            bq_at_site=int(r["quals"][q]), qpos=qpos, qlen=qlen,
            frac_pos=round(qpos / (qlen - 1), 3),
            dist_left=q, dist_right=qlen - 1 - q,
            ref_start=r["ref_start"], cigar=r["cigar"],
            mate_rev=r["mate_rev"],
        ))
    # forward read count and any low-VAF A on forward strand among ref-base reads
    fwd_alt_any = sum(1 for (r, q) in prim if not r["rev"] and q is not None and r["seq"][q].upper() == ALT)
    out[label] = dict(
        primary_n=len(prim),
        ref_nm=dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 3), median=st.median(nm_ref),
                    min=min(nm_ref), max=max(nm_ref)) if nm_ref else None,
        ref_bq=dict(median=st.median(bq_ref)) if bq_ref else None,
        fwd_alt_count=fwd_alt_any,
        alt_detail=detail,
    )

bt = bam_access.open_tumor(); collect(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); collect(bn, "normal"); bn.close()

# neighboring-base context: for the alt reads, list mismatches within +/-10bp window
def window_mismatches(bam, label):
    res = []
    # gather reads overlapping the window once
    snap = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        refpos = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            snap.setdefault(aln.query_name, {})[refpos] = (
                aln.query_sequence[qpos].upper(),
                int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                int(aln.mapping_quality), bool(aln.is_reverse))
    for r in res:
        pass
    return snap

bt = bam_access.open_tumor()
snap = window_mismatches(bt, "tumor"); bt.close()
# find names of alt reads
alt_names = {d["qname"] for d in out["tumor"]["alt_detail"]}
nb = []
for name, cols in snap.items():
    if name not in alt_names:
        continue
    mism = []
    for refpos in sorted(cols):
        if abs(refpos - POS0) > FLANK:
            continue
        base, bq, mapq, rev = cols[refpos]
        if base != REF and refpos != POS0:
            mism.append(dict(offset=refpos - POS0, base=base, bq=bq))
        if refpos == POS0:
            mism.append(dict(offset=0, base=base, bq=bq, SITE=True))
    nb.append(dict(qname=name, mismatches_in_window=mism))
out["tumor_alt_window_mismatches"] = nb

# normal: any A reads at all at deeper BQ threshold scan of window
out["normal_alt_detail"] = out.get("normal", {}).get("alt_detail", [])

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0059/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print(json.dumps(out, indent=2, default=str))