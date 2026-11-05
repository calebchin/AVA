#!/usr/bin/env python
"""Scratch step-2 analysis for VAR0124: mismatch positions within alt reads
(MD tag), short-read/strand structure at the locus, and neighbor-base context."""
import json, sys, re, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 73953148, "T", "A"
POS0 = POS1 - 1


def md_mismatch_offsets(md):
    """Offsets (0-based in read query coords, requires pure-M MD) where ref differs."""
    offs, qpos = [], 0
    for num, op in re.findall(r"(\d+)([ACGTN^]|\^)", md):
        n = int(num)
        qpos += n
        if op == "^":
            pass  # deletion in read vs ref: consumed ref only
        else:
            offs.append(qpos)
            qpos += 1
    return offs


for sample, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"===== {sample} =====")
    alts, refs, short_refs = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            qlen = aln.query_length
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            rec = dict(qname=aln.query_name, base=base, rev=bool(aln.is_reverse), qlen=qlen, qpos=int(qpos),
                       bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                       mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start), md=md)
            if base == ALT:
                alts.append(rec)
            elif base == REF:
                refs.append(rec)
    print("ALT reads (with MD-derived mismatch offsets; offset 0 = read start):")
    for r in alts:
        offs = md_mismatch_offsets(r["md"]) if r["md"] else None
        print("  ", r["qname"], "strand=-" if r["rev"] else "+", f"qlen={r['qlen']} qpos={r['qpos']}",
              f"bq={r['bq']} mq={r['mapq']}", "md=", r["md"], "mm_offsets=", offs,
              [o - r["qpos"] for o in offs or []] and "mm_rel_to_var=" + str([o - r["qpos"] for o in offs]))
    print("REF qlen x strand structure:")
    qs = [r["qlen"] for r in refs]
    print("   qlen agg:", dict(n=len(qs), min=min(qs), median=float(st.median(qs)), max=max(qs)))
    for band, lo, hi in (("<=55bp", 0, 55), ("56-120", 56, 120), (">120", 121, 10_000)):
        b = [r for r in refs if lo <= r["qlen"] <= hi]
        if b:
            f = sum(1 for r in b if not r["rev"]); v = len(b) - f
            print(f"   {band}: n={len(b)} fwd/rev={f}/{v}")
    print("REF short (<=55bp) reads detail:")
    for r in [x for x in refs if x["qlen"] <= 55][:15]:
        print("  ", r["qname"], "strand=-" if r["rev"] else "+", f"qlen={r['qlen']} qpos={r['qpos']}",
              f"bq={r['bq']} mq={r['mapq']}", "md=", r["md"])
    bam.close()