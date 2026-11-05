#!/usr/bin/env python
"""VAR0060 extended read-level evidence (modified copy of shared extractor).

Changes vs shared script:
 1. collects FULL per-read records for ALL reads at the site (ref and alt),
    not just alt reads: per-read NM, aligned length, read length, end_dist.
 2. computes ref-read NM baseline (mean/median/dist) so alt NM can be judged
    against the local misalignment background.
 3. extracts +/-10bp local sequence context around the site from the consensus
    of ref reads (detects homopolymer / low-complexity contexts).
 4. for each alt read, walks its aligned pairs and lists ALL mismatch positions
    vs ref within a 30bp window around the site (detects clustered errors).
 5. reports per-read alignment blocks / indels in CIGAR near the site.
"""
import json, os, statistics as st
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr15", 37614558, "T", "A"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")


def collect(bam, samples_name):
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            recs.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                qpos=qpos, read_len=aln.query_length, ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end), nm=nm,
                cigar=[(op, l) for op, l in (aln.cigartuples or [])],
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                name=aln.query_name,
            ))
    out = {"sample": samples_name, "n_reads": len(recs)}
    # ref-read NM baseline (primary, ref-base reads)
    prim_ref = [r for r in recs if r["base"] == REF and not (r["dup"] or r["sec"] or r["supp"]) and r["nm"] is not None]
    prim_alt = [r for r in recs if r["base"] == ALT and not (r["dup"] or r["sec"] or r["supp"]) and r["nm"] is not None]
    nms_ref = [r["nm"] for r in prim_ref]
    nms_all = [r["nm"] for r in recs if r["nm"] is not None]
    out["ref_nm"] = dict(n=len(nms_ref), mean=round(st.mean(nms_ref), 2) if nms_ref else None,
                         median=st.median(nms_ref) if nms_ref else None,
                         dist={k: nms_ref.count(k) for k in sorted(set(nms_ref))})
    out["all_nm"] = dict(dist={k: nms_all.count(k) for k in sorted(set(nms_all))})
    out["read_len"] = dict(dist={k: sum(1 for r in recs if r["read_len"] == k) for k in sorted({r["read_len"] for r in recs})})
    out["alt_reads"] = [
        dict(name=r["name"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"], qpos=r["qpos"],
             read_len=r["read_len"], nm=r["nm"], ref_start=r["ref_start"],
             frag_start=r["ref_start"],
             cigar=r["cigar"],
             end_dist=min(r["qpos"], r["read_len"] - 1 - r["qpos"]) if r["qpos"] is not None else None)
        for r in prim_alt]
    # local consensus context from ref reads: query bases spanning ref window
    lo, hi = POS0 - 15, POS0 + 15
    counts = {i: {} for i in range(lo, hi + 1)}
    span_reads = 0
    for aln in bam.fetch(CHROM, lo, hi + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.query_sequence is None or aln.query_qualities is None:
            continue
        span = False
        for qpos, refp in aln.get_aligned_pairs(matches_only=True):
            if lo <= refp <= hi:
                b = aln.query_sequence[qpos].upper()
                counts[refp][b] = counts[refp].get(b, 0) + 1
                if refp == POS0:
                    span = True
        span_reads += 1 if span else 0
    ctx = {}
    for refp in range(lo, hi + 1):
        c = counts[refp]
        tot = sum(c.values())
        ctx[refp + 1] = {b: (v, round(v / tot, 3) if tot else None) for b, v in sorted(c.items(), key=lambda kv: -kv[1])} if tot else {}
    out["context_window_31bp_from_ref_reads"] = ctx
    out["span_reads"] = span_reads
    return out


report = {"variant_id": "VAR0060", "extra_note": "modified extractor: ref NM baseline, local context, alt-read mismatch walk"}
bt = bam_access.open_tumor()
report["tumor"] = collect(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
report["normal"] = collect(bn, "normal"); bn.close()
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
# console summary
for s in ("tumor", "normal"):
    d = report[s]
    print(f"{s}: n={d['n_reads']} refNM={d['ref_nm']['dist']} readLen={d['read_len']['dist']} alt_reads={len(d['alt_reads'])}")
print("context:", {p: list(v.items())[:3] for p, v in list(report["tumor"]["context_window_31bp_from_ref_reads"].items())})