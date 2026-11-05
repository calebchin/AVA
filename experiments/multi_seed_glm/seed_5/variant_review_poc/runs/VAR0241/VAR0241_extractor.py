#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0241 (chr17:31963626 A>G).

Additions vs the shared script:
1. alt read table gains: qpos (query offset of the site), full qlen, so end_dist
   can be interpreted against actual read length.
2. REF-read comparison distributions at the same site: end_dist and NM of ref
   reads, so "all alt reads within 30bp of an end" can be tested against the
   site-wide expectation.
3. A +/-10bp local window scan: for the alt reads, count mismatches vs. ref
   within that window (aligned pairs) to see if alt reads carry extra local
   mismatches (misalignment signature), and list pileup heterozygosity nearby.
4. Per-alt-read fragment/mate sanity: mate start and pair coords to confirm
   the 5 distinct starts are genuinely independent fragments.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS1 = 31963626; POS0 = POS1 - 1; REF = "A"; ALT = "G"; CHROM = "chr17"

def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)

def window_info(aln, pos0, win=10):
    """Mismatches to ref within +/-win bp around pos0 using aligned pairs (no label use)."""
    mm = []  # list of (refpos, refbase, querybase)
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        pairs = []
    qseq = aln.query_sequence
    for rp, qp, rb in pairs:
        if rp is None or qp is None:
            continue
        if abs(rp - pos0) <= win and qseq is not None:
            b = qseq[qp].upper()
            if b != rb.upper():
                mm.append((rp, rb.upper(), b))
    return mm

def pileup_window(bam, c0, c1):
    """Base composition from a raw pileup over [c0,c1), primary-like reads only."""
    cols = {}
    for col in bam.pileup(CHROM, c0, c1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
        cols[col.reference_pos + 1] = counts
    return cols

def profile(bam):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        rows = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            qlen = a.query_length or len(a.query_sequence)
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=b, bq=bq, mapq=int(a.mapping_quality),
                             is_rev=a.is_reverse, qpos=qp, qlen=qlen,
                             end_dist=min(qp, qlen - 1 - qp), nm=nm,
                             softclip=softclip_len(a), ref_start=int(a.reference_start),
                             mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
                             wmm=window_info(a, POS0)))
        alt = [r for r in rows if r["base"] == ALT]
        ref = [r for r in rows if r["base"] == REF]
        oth = [r for r in rows if r["base"] not in (REF, ALT)]
        out = dict(depth=len(rows), ref=len(ref), alt=len(alt), other=len(oth),
                   other_bases=[r["base"] for r in oth])
        out["alt_reads"] = [
            dict(strand="-" if r["is_rev"] else "+", bq=r["bq"], mapq=r["mapq"],
                 qpos=r["qpos"], qlen=r["qlen"], end_dist=r["end_dist"], nm=r["nm"],
                 softclip=r["softclip"], ref_start=r["ref_start"], mate=r["mate_start"],
                 window_mism=r["wmm"]) for r in alt]
        ed_alt = [r["end_dist"] for r in alt]
        ed_ref = [r["end_dist"] for r in ref]
        qlens = [r["qlen"] for r in rows]
        out["read_len_alt"] = sorted(set(r["qlen"] for r in alt))
        out["read_len_site"] = dict(med=int(st.median(qlens)) if qlens else None,
                                    min=min(qlens) if qlens else None, max=max(qlens) if qlens else None)
        out["ref_enddist_ge30"] = sum(1 for d in ed_ref if d > 30)
        out["ref_enddist_hist"] = {str(b): sum(1 for d in ed_ref if b <= d < b + 10)
                                   for b in range(0, int(max(ed_ref)) + 1, 10)} if ed_ref else {}
        out["alt_enddist_hist"] = {str(b): sum(1 for d in ed_alt if b <= d < b + 10)
                                   for b in range(0, int(max(ed_alt)) + 1, 10)} if ed_alt else {}
        out["ref_nm"] = {str(k): sum(1 for r in ref if r["nm"] == k) for k in sorted(set(r["nm"] for r in ref))}
        out["alt_nm"] = {str(k): sum(1 for r in alt if r["nm"] == k) for k in sorted(set(r["nm"] for r in alt))}
        out["alt_window_extra_mism"] = [
            dict(ref_start=r["ref_start"], others=[m for m in r["wmm"] if m[0] != POS0])
            for r in alt]
        # fragment-level: unique (ref_start, mate_start) among alt reads
        out["alt_unique_fragments"] = len(set(
            (r["ref_start"], r["mate_start"], r["is_rev"]) for r in alt))
        return out

bt = bam_access.open_tumor()
tum = profile(bt); bt.close()
bn = bam_access.open_normal()
nor = profile(bn); bn.close()

report = dict(variant_id="VAR0241", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              tumor=tum, normal=nor,
              tumor_window_10bp=pileup_window(bt, POS0 - 10, POS0 + 11) if False else None)
# window pileup for both samples (fresh handles since profile consumed old ones? handles already closed -> reopen)
bt = bam_access.open_tumor()
report["tumor_window_10bp"] = pileup_window(bt, POS0 - 10, POS0 + 11); bt.close()
bn = bam_access.open_normal()
report["normal_window_10bp"] = pileup_window(bn, POS0 - 10, POS0 + 11); bn.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0241/extra_features.json", "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))