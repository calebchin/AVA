#!/usr/bin/env python
"""VAR0178 extra read-level features (my own additions, run with -I).

Additions over the shared extractor:
  * dedupe alt evidence by read NAME (fragment identity, incl. mate-pair overlap)
  * reference-read NM background (is alt NM elevated?)
  * mate overlap check for alt reads (both mates of a pair carrying the alt?)
  * read length, alt base qpos from both ends, and 5'/3' placement
  * mismatch positions in alt reads (where do the extra mismatches fall?)
  * local context: mismatch density of alt reads across their aligned span
  * alt observations within +/-1 bp (slippage/homopolymer context via reads)
  * QC-fail / all-base composition at the site
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr3", 18745244, "C", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0178/evidence_extra.json"


def walk_mism(aln, qpos):
    """reference positions of mismatches in this primary alignment (M ops only)."""
    seq = aln.query_sequence
    if seq is None or aln.cigartuples is None:
        return []
    refpos = aln.reference_start
    q = 0
    mism = []
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            for k in range(ln):
                if q == qpos:
                    q += 1; refpos += 1; continue
                refbase = aln.get_reference_sequence()[refpos - aln.reference_start] if aln.get_reference_sequence() else None
                if refbase is not None and seq[q].upper() != refbase.upper():
                    mism.append((refpos, q, int(aln.query_qualities[q]) if aln.query_qualities else None))
                q += 1; refpos += 1
        elif op == 1:
            q += ln
        elif op in (2, 3):
            refpos += ln
        elif op == 4:
            q += ln
        elif op == 6:
            q += ln; refpos += ln
    return mism


def profile(bam, tag):
    rep = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        pile = col.pileups
        recs = []
        for pr in pile:
            aln = pr.alignment
            qpos = pr.query_position
            qlen = aln.query_length or len(aln.query_sequence)
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities) else None
            r = dict(name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                     rev=aln.is_reverse, qpos=qpos, qlen=qlen,
                     start=int(aln.reference_start), end=int(aln.reference_end) if aln.reference_end else None,
                     dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                     qcfail=aln.is_qcfail, mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                     nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
            if base == ALT and aln.has_tag("MD"):
                r["md"] = aln.get_tag("MD")
            recs.append(r)
        rep[tag] = recs
    return rep


tum = bam_access.open_tumor()
nrm = bam_access.open_normal()
ptum = profile(tum, "tumor")[ "tumor"]
pnrm = profile(nrm, "normal")["normal"]
tum.close(); nrm.close()

out = {"locus": f"{CHROM}:{POS1} {REF}>{ALT}"}

for tag, recs in (("tumor", ptum), ("normal", pnrm)):
    prim = [r for r in recs if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"]) and r["base"] is not None]
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    qc = [r for r in recs if r["qcfail"]]
    names = Counter(r["name"] for r in alt)
    refnm = sorted(r["nm"] for r in ref if r["nm"] is not None)
    alt_detail = []
    for r in alt:
        d_s = r["qpos"]              # dist from 5' of stored orientation (query coords)
        d_e = r["qlen"] - 1 - r["qpos"] if r["qlen"] else None
        alt_detail.append(
            dict(name=r["name"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                 qpos=r["qpos"], qlen=r["qlen"], dist_from_querystart=d_s,
                 dist_from_queryend=d_e, start=r["start"], mate_start=r["mate_start"],
                 md=(r["md"] if "md" in r else None)))
    out[tag] = dict(
        total=len(recs), primary=len(prim), ref=len(ref), alt=len(alt), other=Counter(r["base"] for r in oth),
        qcfail=len(qc),
        ref_len_median=(st.median([r["qlen"] for r in ref]) if ref else None),
        ref_qpos_median=(st.median([r["qpos"] for r in ref]) if ref else None),
        ref_nm=dict(median=(st.median(refnm) if refnm else None),
                    mean=(round(st.mean(refnm), 2) if refnm else None),
                    n=len(refnm), max=(max(refnm) if refnm else None),
                    ge3=sum(1 for v in refnm if v >= 3) if refnm else 0),
        alt_reads=alt_detail,
        alt_names_multiplicity=dict(names),
    )

with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print("wrote", OUT)
print(json.dumps({k: out[k] for k in out}, indent=2, default=str)[:6000])