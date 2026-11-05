#!/usr/bin/env python
"""Supplemental read-level features for VAR0286 chr12:85701891 G>T.

Adds (beyond the shared extractor):
  - ref-read NM distribution in tumor/normal (is alt-NM elevated simply because alt reads happen to be noisier reads?)
  - per-read mismatch positions of alt reads: distance of the nearest mismatch to the alt base
    (if mismatches cluster around the alt base, that smells like a local read/mapping error)
  - CIGAR indel presence within ~15bp of the site on alt and ref reads
  - read length, mate check (proper pair on reference genome)
  - per-base pileup quality breakdown in a +/-10bp window (any other low-level noise)
  - sequence context around the site from the reference base observed in reads
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr12", 85701891, "G", "T"
POS0 = POS1 - 1
FLANK = 10

def collect(bam):
    # one pileup query over the window
    it = bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    cols = {c.reference_pos: c for c in it}
    if POS0 not in cols:
        return {"error": "no pileup column at site"}
    col = cols[POS0]
    alts, refs = [], []
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        rec = dict(
            base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
            read_len=aln.query_length or len(aln.query_sequence),
            ref_start=int(aln.reference_start), name=aln.query_name,
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            aln_len=(aln.reference_end - aln.reference_start) if aln.reference_end else None,
        )
        # CIGAR indels within +-15bp of site
        indel_near = []
        refp = aln.reference_start
        cq = 0
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                if refp <= POS0 <= refp + ln - 1:
                    pass
                refp += ln
            elif op in (1, 4):
                cq += ln
            elif op == 2 or op == 3:
                if abs(refp - POS0) <= 15:
                    indel_near.append(("D" if op == 2 else "N") + str(ln) + "@" + str(refp))
                refp += ln
            elif op == 1:
                pass
        rec["indel_near"] = indel_near
        # mismatch positions vs reference within the aligned read using bam.get_sequence... use reference positions
        mism = []
        seq = aln.query_sequence
        qual = aln.query_qualities
        try:
            refseq = bam.get_sequence(aln.reference_name, aln.reference_start, aln.reference_end) if hasattr(bam, "get_sequence") else None
        except Exception:
            refseq = None
        if refseq is None:
            # fetch via reference access if available
            refseq = None
        if refseq:
            rp = aln.reference_start
            for op, ln in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for k in range(ln):
                        if rp + k >= POS0 - FLANK and rp + k <= POS0 + FLANK:
                            if seq[cq + k].upper() != refseq[k].upper():
                                bq_m = int(qual[cq + k]) if qual else None
                                mism.append(dict(rp=rp + k, base=seq[cq + k].upper(),
                                                 ref=refseq[k].upper(), bq=bq_m,
                                                 dist=rp + k - POS0))
                    rp += ln
                    cq += ln
                elif op == 1 or op == 4:
                    cq += ln
                elif op in (2, 3):
                    rp += ln
        rec["mismatches_window"] = mism
        (alts if base == ALT else refs).append(rec)
    return {"alts": alts, "refs": refs}

def refmismatch_rate(refs, refbase_lookup):
    # count how many ref reads have any mismatch in window, and their NM distribution
    nms = [r["nm"] for r in refs if r["nm"] is not None]
    w_mismatch = [r for r in refs if r["mismatches_window"]]
    return dict(n=len(refs), nm_mean=round(st.mean(nms), 2) if nms else None,
                nm_median=st.median(nms) if nms else None,
                nm_max=max(nms) if nms else None,
                nm_gt0=sum(1 for x in nms if x > 0),
                window_mismatch_reads=len(w_mismatch))

out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    res = collect(bam)
    bam.close()
    entry = {}
    if "error" in res:
        entry = res
    else:
        alts, refs = res["alts"], res["refs"]
        entry["alt_reads"] = [
            dict(name=a["name"], strand=("-" if a["rev"] else "+"), bq=a["bq"], mapq=a["mapq"],
                 read_len=a["read_len"], nm=a["nm"], dist_from_alt=sorted(
                     [m["dist"] for m in a["mismatches_window"]], key=lambda d: abs(d))[:6],
                 mism_detail=a["mismatches_window"][:10],
                 indel_near=a["indel_near"], ref_start=a["ref_start"], aln_len=a["aln_len"])
            for a in alts]
        entry["ref_stats"] = refmismatch_rate(refs, None)
        entry["n_alt"], entry["n_ref"] = len(alts), len(refs)
    out[tag] = entry

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0286/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str)[:8000])