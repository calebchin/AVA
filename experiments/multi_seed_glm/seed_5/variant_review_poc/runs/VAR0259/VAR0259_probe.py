#!/usr/bin/env python
"""VAR0259 custom read-level probes. Derivative of the shared extractor (same
bam_access helper); adds: ref-read NM baseline, per-read local mismatch context,
alt-read mate/fragment detail, neighborhood base context, indel/skip probing."""
import os, sys, statistics as st
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 54913691, "G", "T"
POS0 = POS1 - 1

def fetch_reads(bam, chrom, pos0, win=0):
    reads = []
    for r in bam.fetch(chrom, pos0, pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        reads.append(r)
    return reads

def mismatch_profile(bam, chrom, pos0, ref, alt, win=25):
    """For reads spanning pos0, count mismatches anywhere in [pos0-win, pos0+win] per read."""
    lo, hi = pos0 - win, pos0 + win
    out = []
    for r in bam.fetch(chrom, lo, hi):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        if r.mapping_quality < 1:
            continue
        try:
            refseq = r.get_reference_sequence().upper()
        except Exception:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        if not refseq or not seq:
            continue
        altbase_here = False
        mism = []
        nmm_local = 0
        for q, rp in r.get_aligned_pairs(matches_only=True):
            if q is None or rp is None:
                continue
            if lo <= rp <= hi:
                b = seq[q].upper()
                rb = refseq[rp - r.reference_start]
                if quals is not None and quals[q] < 15:
                    continue
                if b != rb:
                    nmm_local += 1
                    mism.append((rp, rb + ">" + b))
                if rp == pos0 and b == alt:
                    altbase_here = True
        out.append(dict(qname=r.query_name, strand=("-" if r.is_reverse else "+"),
                        mapq=r.mapping_quality, start=r.reference_start,
                        alt=altbase_here, mism=nmm_local, mmlist=mism))
    return out

def probe(sample_name, bam):
    print(f"===== {sample_name} =====")
    refseq_ref = None
    # 0) reference base per reference from one read's aligned pairs (sanity)
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        for rp, qp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                refseq_ref = r.query_sequence[qp] if r.is_reverse and False else None
        break
    # 1) pileup incl. indels at locus
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        bases = Counter()
        for pr in col.pileups:
            qp = pr.query_position
            if qp is not None and pr.alignment.query_sequence:
                bases[pr.alignment.query_sequence[qp].upper()] += 1
        print(f"pileup@pos: {dict(bases)}")
    # 2) NM baseline for all primary reads at locus
    nms, nms_ref = [], []
    for r in fetch_reads(bam, CHROM, POS0):
        try:
            nm = int(r.get_tag("NM"))
        except KeyError:
            nm = None
        if nm is not None:
            nms.append(nm)
    if nms:
        print(f"NM all primary at locus: n={len(nms)} med={st.median(nms)} min={min(nms)} max={max(nms)} mean={round(st.mean(nms),2)}")
    # 3) per-read mismatch context across +-25bp window
    prof = mismatch_profile(bam, CHROM, POS0, REF, ALT, win=25)
    alt_ids = [p for p in prof if p["alt"]]
    ref_ids = [p for p in prof if not p["alt"]]
    print(f"window +/-25bp mismatch burden: alt-reads n={len(alt_ids)} med={st.median([p['mism'] for p in alt_ids]) if alt_ids else None} mm={[(p['qname'],p['strand'],p['mapq'],p['mism']) for p in alt_ids]}")
    mm_ref = [p["mism"] for p in ref_ids]
    if mm_ref:
        print(f"  ref-reads n={len(mm_ref)} med={st.median(mm_ref)} mean={round(st.mean(mm_ref),2)} max={max(mm_ref)}")
    # 4) alt read mates / fragment detail (via pileup, which resolves qpos directly)
    print("alt-read fragment detail:")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or not aln.query_sequence:
                continue
            if aln.query_sequence[qp].upper() != ALT:
                continue
            r = aln
            bq = r.query_qualities[qp] if r.query_qualities else None
            print(f"  {r.query_name} strand={'-' if r.is_reverse else '+'} start={r.reference_start} end={r.reference_end} "
                  f"mapq={r.mapping_quality} bq={bq} qpos={qp} qlen={r.query_length} tlen={r.template_length} "
                  f"mate_ref={r.next_reference_name if r.next_reference_id >= 0 else None}/{r.next_reference_start} "
                  f"dup={r.is_duplicate} sec={r.is_secondary} supp={r.is_supplementary} proper={r.is_proper_pair}")
    # 5) neighborhood context: non-ref bases within +/-10bp (both samples)
    for off in range(-10, 11):
        p = POS0 + off
        if p == POS0:
            continue
        bases = {}
        nbam = bam
        for col in nbam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != p:
                continue
            c = Counter(pr.alignment.query_sequence[pr.query_position].upper()
                        for pr in col.pileups
                        if pr.query_position is not None and pr.alignment.query_sequence)
            if len(c) > 1:
                bases = dict(c)
        if bases and len(bases) > 1:
            print(f"  neighborhood chr2:{p+1}: {bases}")

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    b = opener()
    probe(name, b)
    b.close()