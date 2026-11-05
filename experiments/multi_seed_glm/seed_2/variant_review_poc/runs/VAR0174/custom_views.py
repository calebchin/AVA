#!/usr/bin/env python
"""Custom read-level views for VAR0174 (chr8:95423640 C>T).
Derived features on top of the shared extractor (no verdict, evidence only):
  - ref-read NM distribution (baseline for misalignment burden)
  - per-read detail for ALL primary reads at site: NM, read length, qpos from ends
  - for alt reads: where their other mismatches fall (C>T miscalls elsewhere?)
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT, OUT = "chr8", 95423640, "C", "T", "custom_views.json"
pos0 = POS1 - 1

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                rows.append(dict(kind="skip", strand="-" if aln.is_reverse else "+", mapq=int(aln.mapping_quality)))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # locate other mismatches vs reference within the aligned part
            other_mm = None
            try:
                pairs = aln.get_aligned_pairs(matches_only=False)
                seq = aln.query_sequence
                refm = aln.get_reference_sequence()
            except Exception:
                pairs = None
            try:
                rpos_list = [p.reference_pos for p in (pairs or [])]
                mm_pos = []
                qi, ri = 0, 0
                for cig, l in (aln.cigartuples or []):
                    if cig == 0:
                        for k in range(l):
                            r = aln.reference_start + ri + k
                            if 0 <= r < len(refm) and refm[r].upper() != "N":
                                if seq[qi + k].upper() != refm[r].upper() and (qi + k) != qpos:
                                    mm_pos.append(r - pos0)
                        qi += l; ri += l
                    elif cig == 1:
                        qi += l
                    elif cig == 2:
                        ri += l
                other_mm = mm_pos
            except Exception:
                other_mm = None
            rows.append(dict(kind=base, baseq=bq, mapq=int(aln.mapping_quality),
                             strand="-" if aln.is_reverse else "+",
                             qlen=aln.query_length or len(aln.query_sequence),
                             qpos=qpos, dist_start=qpos,
                             dist_end=(aln.query_length or len(aln.query_sequence)) - 1 - qpos,
                             nm=nm, other_mm=other_mm))
    return rows

bt = bam_access.open_tumor()
tumor = collect(bt); bt.close()
bn = bam_access.open_normal()
normal = collect(bn); bn.close()

def summarize(rows):
    ref = [r for r in rows if r.get("kind") == REF]
    alt = [r for r in rows if r.get("kind") == ALT]
    nms = [r["nm"] for r in ref if r["nm"] is not None]
    out = dict(
        n_ref=len(ref), n_alt=len(alt),
        ref_nm=dict(n=len(nms), median=(st.median(nms) if nms else None),
                    mean=(round(st.mean(nms), 2) if nms else None),
                    min=(min(nms) if nms else None), max=(max(nms) if nms else None),
                    ge3=sum(1 for v in nms if v >= 3)),
        alt_detail=[dict(strand=r["strand"], baseq=r["baseq"], mapq=r["mapq"], qlen=r["qlen"],
                         dist_start=r["dist_start"], dist_end=r["dist_end"], nm=r["nm"],
                         other_mm=r["other_mm"]) for r in alt],
        ref_read_lengths=sorted({r["qlen"] for r in ref}),
    )
    q = [r["baseq"] for r in ref if r["baseq"] is not None]
    out["ref_baseq_low"] = sorted(v for v in q if v < 20)
    return out

report = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              tumor=summarize(tumor), normal=summarize(normal))
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))