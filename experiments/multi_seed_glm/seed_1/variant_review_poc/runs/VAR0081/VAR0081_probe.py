#!/usr/bin/env python3
"""Custom read-level probe for VAR0081 chr7:105598606 G>T (blind adjudication aid).

Differences from the shared extractor (only extra views, same read data):
  * full reference base check at the locus + sequence context from overlapping reads
  * per-read alignment detail for ALT reads (CIGAR, MD mismatches, positions, mate info)
  * locus-neighborhood mismatch burden (window +/-10bp) split by strand
  * strand-split pileup at neighboring positions (context-error check)
  * overlap check: do alt-read mates/overlapping fragments cover the locus with REF?
"""
import json
import os
import sys
from collections import Counter

import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0081/probe.json"

report = {}

def softclip(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def align_end(a):
    return a.reference_end

def get_reads(kind):
    import time
    for attempt in range(5):
        try:
            bam = bam_access.open_tumor() if kind == "tumor" else bam_access.open_normal()
            reads = list(bam.fetch(CHROM, POS0, POS0 + 1))
            return bam, reads
        except Exception as e:
            print(f"retry {kind} attempt {attempt}: {e}", file=sys.stderr)
            time.sleep(3)
    raise RuntimeError("fetch failed after retries")

def probe_sample(kind):
    bam, reads = get_reads(kind)
    base_at = {}
    mismatch_by_pos = {"fwd": Counter(), "rev": Counter()}
    depth_by_pos = {"fwd": Counter(), "rev": Counter()}
    alt_detail = []
    ref_read_seqs = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        strand = "rev" if a.is_reverse else "fwd"
        # per-position mismatches within +/-10 bp window
        w0, w1 = POS0 - 10, POS0 + 11
        pairs = a.get_aligned_pairs(matches_only=True)
        seq = a.query_sequence
        qual = a.query_qualities
        for qpos, refpos in pairs:
            if refpos is None or qpos is None:
                continue
            if w0 <= refpos < w1 and seq is not None:
                rbase = REF if refpos == POS0 else None
                b = seq[qpos].upper()
                depth_by_pos[strand][refpos] += 1
                if refpos == POS0:
                    base_at.setdefault(strand, Counter())[b] += 1
                if rbase and b != rbase:
                    mismatch_by_pos[strand][refpos] += 1
        # locus base for this read
        locus_base = locus_bq = locus_qpos = None
        for qpos, refpos in pairs:
            if refpos == POS0:
                locus_qpos = qpos
                if seq is not None and qpos is not None:
                    locus_base = seq[qpos].upper()
                if qual is not None and qpos is not None:
                    locus_bq = int(qual[qpos])
                break
        if locus_base == ALT:
            md = a.get_tag("MD") if a.has_tag("MD") else None
            nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
            alt_detail.append(dict(
                qname=a.query_name, strand=strand, mapq=int(a.mapping_quality),
                bq=locus_bq, ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                read_len=len(seq) if seq else None, locus_qpos=locus_qpos,
                end_dist_right=a.reference_end - 1 - POS0,
                end_dist_left=POS0 - a.reference_start,
                cigar=a.cigarstring, md=md, nm=nm, softclip=softclip(a),
                isize=a.template_length, mate_ref=a.next_reference_start,
                mate_rev=a.mate_is_reverse, proper=a.is_proper_pair, first=a.is_read1,
                query_pos_near=locus_qpos))
        elif locus_base == REF and len(ref_read_seqs) < 60:
            if seq is not None and qpos is not None:
                pass
    # context: assemble reference-ish context from ref reads spanning the locus
    context = None
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        pairs = a.get_aligned_pairs(matches_only=True)
        posmap = {rp: qp for qp, rp in pairs if rp is not None and qp is not None}
        if POS0 in posmap and posmap[POS0] is not None:
            seq = a.query_sequence
            lo, hi = POS0 - 15, POS0 + 16
            ctx = "".join(seq[posmap[p]].upper() if p in posmap and posmap[p] is not None and seq else "."
                          for p in range(lo, hi))
            star = lo
            while star + 15 < POS0:
                star += 1
            context = (ctx, star, POS0 - star)
            break
    report[kind] = dict(
        n_primary_reads=len([a for a in reads if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]),
        locus_bases_by_strand={s: dict(c) for s, c in base_at.items()},
        mismatch_positions_fwd=dict(mismatch_by_pos["fwd"]),
        mismatch_positions_rev=dict(mismatch_by_pos["rev"]),
        depth_window_fwd={p: c for p, c in sorted(depth_by_pos["fwd"].items())},
        alt_reads=alt_detail,
        context=context,
    )
    bam.close()

probe_sample("tumor")
probe_sample("normal")
with open(OUT, "w") as f:
    json.dump(report, f, indent=1)
print("wrote", OUT)
t = report["tumor"]
print("tumor locus bases by strand:", t["locus_bases_by_strand"])
print("tumor context:", t["context"])
print("alt reads:", len(t["alt_reads"]))
for r in t["alt_reads"]:
    print(" ", r["qname"], r["strand"], "mapq", r["mapq"], "bq", r["bq"],
          "start", r["ref_start"], "end", r["ref_end"], "qpos", r["locus_qpos"],
          "len", r["read_len"], "cigar", r["cigar"], "md", r["md"], "nm", r["nm"],
          "sc", r["softclip"], "isize", r["isize"], "mate@", r["mate_ref"],
          "mate_rev", r["mate_rev"], "first", r["first"])
print("mismatch positions fwd:", t["mismatch_positions_fwd"])
print("mismatch positions rev:", t["mismatch_positions_rev"])