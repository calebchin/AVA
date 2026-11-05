#!/usr/bin/env python
"""Custom read-level view v2 for VAR0076 chr7:139487303 C>T.
Fixes v1: builds the reference sequence over a +/-60bp window from the REF-read
consensus (ref NM median 0, max 1 -> consensus ~ reference), then computes true
per-read mismatch positions for the alt reads.
"""
import sys, os, json, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 139487303 - 1, "C", "T"
WIN = 60

def load_prim(bam):
    prim = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            prim.append(dict(aln=a, qp=pr.query_position,
                             base=a.query_sequence[pr.query_position].upper(),
                             bq=int(a.query_qualities[pr.query_position]) if a.query_qualities is not None else None))
    return prim

def build_consensus(ref_reads):
    """ref-base per window position from ref reads (aligned M blocks)."""
    counts = {}
    for p in ref_reads:
        a = p["aln"]
        seq = a.query_sequence
        q = a.query_qualities
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if POS0 - WIN <= rp <= POS0 + WIN and qp is not None and seq is not None:
                counts.setdefault(rp, Counter())[seq[qp].upper()] += 1
    return {rp: c.most_common(1)[0][0] for rp, c in counts.items()}, counts

def read_mismatches(aln, consensus):
    mm = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if POS0 - WIN <= rp <= POS0 + WIN:
            rb = consensus.get(rp)
            b = seq[qp].upper()
            bq = int(qual[qp]) if qual is not None else None
            if rb is not None and b != rb:
                mm.append((rp, rb, b, bq))
    # indels in window
    ind = []
    if aln.cigartuples:
        rpos = aln.reference_start
        for op, l in aln.cigartuples:
            if op in (2, 3):
                if POS0 - WIN <= rpos <= POS0 + WIN:
                    ind.append((rpos, "D%d" % l, op))
            if op in (0, 2, 3, 7, 8):
                if op != 1:
                    rpos += l
    return mm, ind

out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    prim = load_prim(bam)
    ref_r = [p for p in prim if p["base"] == REF]
    alt_r = [p for p in prim if p["base"] == ALT]
    oth = [p["base"] for p in prim if p["base"] not in (REF, ALT)]
    consensus, _ = build_consensus(ref_r)
    ref_nm = []
    for p in ref_r:
        try:
            ref_nm.append(int(p["aln"].get_tag("NM")))
        except KeyError:
            pass
    # per-alt-read true mismatch detail
    detail = []
    for p in alt_r:
        a = p["aln"]
        qlen = a.query_length or len(a.query_sequence)
        mm, ind = read_mismatches(a, consensus)
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        detail.append(dict(
            strand=("-" if a.is_reverse else "+"), bq=p["bq"], mapq=int(a.mapping_quality),
            read_len=qlen, var_qpos=p["qp"], distL=p["qp"], distR=qlen - 1 - p["qp"],
            NM=nm, start=int(a.reference_start),
            window_mismatches=[(rp - POS0, rb, b, bq) for rp, rb, b, bq in mm],
            window_indels=ind))
    # normal low-freq T scan + ref-read alt-noise within window (consensus disagreements)
    ref_noise = {}
    for p in ref_r:
        mm, _ = read_mismatches(p["aln"], consensus)
        for rp, rb, b, bq in mm:
            ref_noise[(rp - POS0, b)] = ref_noise.get((rp - POS0, b), 0) + 1
    out[tag] = dict(
        primary=len(prim), alt=len(alt_r), ref=len(ref_r), other_bases=oth,
        window_span=[min(consensus), max(consensus)],
        consensus_at_site=consensus.get(POS0),
        ref_NM=dict(n=len(ref_nm), mean=round(float(st.mean(ref_nm)), 2) if ref_nm else None,
                    median=float(st.median(ref_nm)) if ref_nm else None, max=max(ref_nm) if ref_nm else None),
        ref_noise_hotspots=sorted(((o, b, c) for (o, b), c in ref_noise.items() if c >= 2)),
        alt_detail=detail)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0076/custom_view.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

for tag, d in out.items():
    print(f"== {tag}: primary={d['primary']} alt={d['alt']} ref={d['ref']} other={d['other_bases']} "
          f"consensus@site={d['consensus_at_site']} window={d['window_span']}")
    print(f"   ref NM: {d['ref_NM']}   ref-read noise hotspots in +/-60bp (offset,base,count): {d['ref_noise_hotspots']}")
    for i, r in enumerate(d["alt_detail"]):
        print(f"   alt#{i}: {r['strand']} bq={r['bq']} mq={r['mapq']} len={r['read_len']} "
              f"qpos={r['var_qpos']} L/R={r['distL']}/{r['distR']} NM={r['NM']} start={r['start']} indels={r['window_indels']}")
        print(f"        window mismatches (offset,ref,read,bq): {r['window_mismatches']}")