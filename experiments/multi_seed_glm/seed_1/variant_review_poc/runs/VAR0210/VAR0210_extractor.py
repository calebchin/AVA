#!/usr/bin/env python
"""VAR0210 custom view: extended read-level evidence around chr12:85701892 C>T.

Copied and extended from the shared extract_pileup_features.py. Changes I made:
  1. Full-locus dump of every primary read at the site (both samples): name-less
     per-read record = strand, bq, mq, end_dist, nm, CIGAR ops summary, mate flag.
  2. Baseline NM distribution of the REF reads (to compare alt-read NM against).
  3. Window scan (+/-50bp): total aligned depth and non-ref base counts per position
     in tumor and normal, to see whether the region is broadly noisy or the alt is
     a lone call, and whether neighboring positions show C>T-like error clusters.
  4. For the three alt reads, exact list of mismatched query positions (base/ref
     context at each) over their aligned span -> do these reads carry many other
     mismatches (misalignment/error-prone)?
  5. Normal sample checked for the alt at lower granularity too, and window scan.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 85701892
POS0 = POS1 - 1
FLANK = 50

def fetch_site_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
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
            cig = aln.cigarstring or ""
            out.append(dict(base=base, bq=bq, mq=int(aln.mapping_quality),
                            rev=bool(aln.is_reverse), qpos=qpos, nm=nm,
                            dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                            supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                            start=int(aln.reference_start), cig=cig[:60],
                            mate_rev=bool(aln.mate_is_reverse) if aln.is_paired else None))
    return out

def window_scan(bam, lo, hi):
    """Per-position: count of reads, counts of non-reference bases."""
    res = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = {"A":0,"C":0,"G":0,"T":0,"N":0}
        ndel = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                ndel += 1
            else:
                cnt[aln.query_sequence[q].upper()] += 1
        depth = sum(cnt.values())
        consensus = max(cnt.values()) if depth else 0
        res[p + 1] = dict(depth=depth, A=cnt["A"], C=cnt["C"], G=cnt["G"],
                          T=cnt["T"], N=cnt["N"], ndel=ndel,
                          n_nonref=depth - consensus + ndel,
                          base=("-" if ndel and not depth else
                                max(cnt, key=cnt.get) if consensus > 0 else None))
    return res

def per_read_mismatches(bam, start, end, ref_start):
    """For one read: list (refpos, refbase, readbase, bq) at mismatched columns."""
    mm = []
    for col in bam.pileup(CHROM, start, end, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if int(aln.reference_start) != ref_start or aln.is_duplicate or \
               aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            rb = col.get_ref_sequence().upper()[col.reference_pos - col.reference_start if False else (col.reference_pos - col.clipped_start)] if False else None
            # simpler: read base vs reference base from bam reference
            b = aln.query_sequence[q].upper()
            rb = None
            try:
                rb = bam.get_reference_sequence().upper()
            except Exception:
                rb = None
            if rb is not None and col.reference_pos < len(rb):
                r = rb[col.reference_pos]
                bq_ = int(aln.query_qualities[q]) if aln.query_qualities else None
                if r != b and (col.reference_pos - start) <= (end - start):
                    mm.append(dict(pos=col.reference_pos + 1, ref=r, read=b, bq=bq_,
                                   enddist=min(q, (aln.query_length or 0) - 1 - q)))
        break  # pileups: one read per record per column loop -- handled by filter above
    return mm

report = dict(variant_id="VAR0210", chrom=CHROM, pos=POS1, flanking_bp=FLANK)

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    site = fetch_site_reads(bam)
    prim = [r for r in site if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])]
    ref_reads = [r for r in prim if r["base"] == "C"]
    alt_reads = [r for r in prim if r["base"] == "T"]
    nms_ref = [r["nm"] for r in ref_reads if r["nm"] is not None]

    win = window_scan(bam, POS0 - FLANK, POS0 + FLANK + 1)
    noisy = {str(p): v for p, v in win.items() if p != POS0 and v["n_nonref"] > 0}
    # alt reads' other mismatches (within their own aligned span), via MD-tag aligned pairs
    alt_detail = []
    for r in alt_reads:
        mm = []
        md_ok = True
        for aln in bam.fetch(CHROM, r["start"], r["start"] + 200):
            if int(aln.reference_start) != r["start"] or \
               aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            try:
                pairs = aln.get_aligned_pairs(with_seq=True)
            except Exception:
                md_ok = False
                pairs = None
            if pairs is None:
                break
            for q, rp, rs in pairs:
                if rp is None or q is None or rs is None:
                    continue
                b = aln.query_sequence[q].upper()
                rs = rs.upper()
                if rs != b:
                    bq_ = int(aln.query_qualities[q]) if aln.query_qualities else None
                    mm.append(dict(pos=rp + 1, ref=rs, read=b, bq=bq_,
                                   enddist=min(q, (aln.query_length or 0) - 1 - q)))
            break
        alt_detail.append(dict(start=r["start"], rev=r["rev"], bq=r["bq"], mq=r["mq"],
                               nm=r["nm"], md_ok=md_ok, n_mm=len(mm),
                               mismatch_positions=mm[:40], cig=r["cig"], mate_rev=r["mate_rev"]))
    report[tag] = dict(
        site_all_reads=[dict(base=r["base"], bq=r["bq"], mq=r["mq"], rev=r["rev"],
                             nm=r["nm"], start=r["start"], cig=r["cig"]) for r in site],
        primary_depth=len(prim),
        ref_nm=dict(n=len(nms_ref), median=None if not nms_ref else round(float(st.median(nms_ref)), 2),
                    max=None if not nms_ref else max(nms_ref),
                    hist=sorted(set(nms_ref)) if nms_ref else []),
        ref_nm_counts=None,
        alt_n=len(alt_reads),
        alt_detail=alt_detail,
        window_noisy_positions=noisy,
        window_summary=dict(
            n_positions=len(win),
            n_positions_with_nonref=sum(1 for v in win.values() if v["n_nonref"] > 0),
            max_nonref_any_pos=None if not win else max(v["n_nonref"] for v in win.values()),
            depth_range=None if not win else (min(v["depth"] for v in win.values()),
                                              max(v["depth"] for v in win.values())),
        ),
    )
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0210/evidence_extra.json", "w") as fh:
    json.dump(report, fh, indent=2)

# --- print compact summary ---
for tag in ("tumor", "normal"):
    s = report[tag]
    print(f"== {tag}: primary_depth={s['primary_depth']}")
    from collections import Counter
    bc = Counter(r["base"] for r in s["site_all_reads"])
    print("   base counts:", dict(bc))
    print(f"   ref-read NM baseline: {s['ref_nm']}")
    print(f"   window: {s['window_summary']}")
    nz = {k: v for k, v in s["window_noisy_positions"].items()}
    print(f"   positions with any non-ref base ({len(nz)}):")
    for k in sorted(nz):
        print(f"     {k}: {nz[k]}")
    if tag == "tumor":
        print("   alt reads detail:")
        for d in s["alt_detail"]:
            print(f"     start={d['start']} rev={d['rev']} bq={d['bq']} mq={d['mq']} nm={d['nm']} n_mm={d['n_mm']} cig={d['cig']}")
            for m in d["mismatch_positions"]:
                print(f"        {m}")