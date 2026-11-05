#!/usr/bin/env python
"""Modified extractor for VAR0185 (chr5:72430046 T>A).

Adds to the base report:
  - local sequence context +/-15bp around the locus (from REF reads' query sequence,
    i.e. the observed reference) to check for homopolymer / low-complexity context
  - non-primary (dup/secondary/supplementary) reads carrying or not carrying the alt
  - mate corroboration: for each fragment with an alt read, does its mate also span
    the locus, and if so does the mate carry ref or alt?
  - nearby-mismatch profile of alt reads in a +/-10bp window
  - base-quality histogram of ref reads by strand
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 72430046, "T", "A"
POS0 = POS1 - 1


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def fetch_spanning(bam, pad=150):
    out = []
    for aln in bam.fetch(CHROM, POS0 - pad, POS0 + pad):
        if not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
            out.append(aln)
    return out


def base_at(aln, pos0):
    """(base, bq, qpos) or None if aln does not cover pos0 with a simple base."""
    if aln.query_sequence is None or aln.reference_start is None:
        return None
    refpos = aln.reference_start
    qpos = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):          # M/=/X consume both
            if refpos <= pos0 < refpos + ln:
                qp = qpos + (pos0 - refpos)
                bq = aln.query_qualities[qp] if aln.query_qualities is not None else None
                return (aln.query_sequence[qp].upper(), bq, qp)
            refpos += ln
            qpos += ln
        elif op == 1:                # I consume query only
            qpos += ln
        elif op in (2, 3):           # D/N consume reference only
            if refpos <= pos0 < refpos + ln:
                return None
            refpos += ln
        elif op == 4:                # softclip query only
            qpos += ln
        elif op == 5:                # H
            pass
        elif op == 6:
            qpos += (refpos + ln - (refpos))
        else:
            pass
        if refpos > pos0:
            break
    return None


def main():
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0185/evidence_extra.json"
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"variant_id": "VAR0185", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}

    for tag, bam in (("tumor", bt), ("normal", bn)):
        alns = fetch_spanning(bam)
        site = []
        for aln in alns:
            b = base_at(aln, POS0)
            if b is not None:
                site.append((aln, b[0], b[1], b[2]))
        prim = [(a, b, q, qp) for (a, b, q, qp) in site]
        ref_reads = [x for x in prim if x[1] == REF]
        alt_reads = [x for x in prim if x[1] == ALT]
        other = [x for x in prim if x[1] not in (REF, ALT)]

        # local context from ref reads (-15..+15); observed ref sequence
        ctx = Counter()
        for (aln, _, _, _) in ref_reads:
            if aln.query_sequence is None or aln.reference_start is None:
                continue
            refpos = aln.reference_start
            qpos = 0
            for op, ln in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        p = refpos + i
                        if abs(p - POS0) <= 15:
                            ctx[p] += 1  # count only coverage first pass
                    refpos += ln
                    qpos += ln
                elif op == 1:
                    qpos += ln
                elif op in (2, 3):
                    refpos += ln
                elif op == 4:
                    qpos += ln
                if refpos > POS0 + 15:
                    break
        lo, hi = POS0 - 15, POS0 + 15
        seq, covg = "", []
        for p in range(lo, hi + 1):
            c = ctx.get(p, 0)
            covg.append(c)
        # second pass: majority base per position from ref reads
        bases_by_pos = {}
        for (aln, _, _, _) in ref_reads:
            if aln.query_sequence is None or aln.reference_start is None:
                continue
            refpos = aln.reference_start
            qpos = 0
            for op, ln in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        p = refpos + i
                        if lo <= p <= hi:
                            bases_by_pos.setdefault(p, Counter())[aln.query_sequence[qpos + i].upper()] += 1
                    refpos += ln
                    qpos += ln
                elif op == 1:
                    qpos += ln
                elif op in (2, 3):
                    refpos += ln
                elif op == 4:
                    qpos += ln
                if refpos > hi:
                    break
        seq = ""
        for p in range(lo, hi + 1):
            c = bases_by_pos.get(p)
            seq += ("" if not c or max(c.values()) < 3 or p == POS0 else max(c.items(), key=lambda kv: kv[1])[0])

        # alt-read detail: nearby mismatches within +/-10bp vs the ref-read consensus, mate check
        alt_detail = []
        for (aln, base, bq, qp) in alt_reads:
            qlen = len(aln.query_sequence)
            mm = []                      # mismatching positions in window (excluding the site)
            for aln2 in alns:
                if aln2.query_name == aln.query_name:
                    break
            # fetch mates
            mate_spans = None
            try:
                mate_read = bam.mate(aln)
                mb = base_at(mate_read, POS0)
                mate_spans = dict(mate_overlaps_locus=mb is not None,
                                  mate_base=(mb[0] if mb else None),
                                  mate_strand=("-" if mate_read.is_reverse else "+"),
                                  mate_proper=mate_read.is_proper_pair)
            except (ValueError, AttributeError):
                mate_spans = dict(mate_overlaps_locus=None, note="mate unavailable/supplementary")
            # nearby mismatches on this read vs consensus bases
            refpos, qpos = aln.reference_start, 0
            for op, ln in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        p = refpos + i
                        if lo <= p <= hi and p != POS0 and refpos + i and (p in bases_by_pos):
                            cb = bases_by_pos[p]
                            if max(cb.values()) >= 5:
                                cons = max(cb.items(), key=lambda kv: kv[1])[0]
                                ob = aln.query_sequence[qpos + i]
                                if ob.upper() != cons and (aln.query_qualities is None or aln.query_qualities[qpos + i] > 20):
                                    mm.append(int(p - POS0))
                    refpos += ln
                    qpos += ln
                elif op == 1:
                    qpos += ln
                elif op in (2, 3):
                    refpos += ln
                elif op == 4:
                    qpos += ln
                if refpos > hi:
                    break
            alt_detail.append(dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                                   bq=bq, mapq=aln.mapping_quality, qpos=qp, qlen=qlen,
                                   end_dist=min(qp, qlen - 1 - qp), ref_start=int(aln.reference_start),
                                   nearby_other_mismatches_window10=len(mm),
                                   nearby_mm_offset_rel_to_alt=mm, mate=mate_spans))

        # non-primary alt
        np_alt = 0
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            b = base_at(aln, POS0)
            if b and b[0] == ALT and aln.query_sequence is not None:
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    np_alt += 1

        # ref-read BQ by strand
        refbq_fwd = [x[2] for x in ref_reads if not x[0].is_reverse]
        refbq_rev = [x[2] for x in ref_reads if x[0].is_reverse]

        report[tag] = dict(
            primary_site_depth=len(prim), ref=len(ref_reads), alt=len(alt_reads), other=len(other),
            alt_strand_fwd=sum(1 for x in alt_reads if x[0].is_reverse is False),
            alt_strand_rev=sum(1 for x in alt_reads if x[0].is_reverse),
            context_minus15_to_plus15="".join(s if s else "?" for s in seq),
            context_coverage_min=min(covg), context_coverage_median=st.median(covg),
            alt_detail=alt_detail,
            nonprimary_alt_reads=np_alt,
            ref_bq_median_fwd=(st.median(refbq_fwd) if refbq_fwd else None),
            ref_bq_median_rev=(st.median(refbq_rev) if refbq_rev else None),
        )
    bt.close(); bn.close()
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({t: {k: v for k, v in report[t].items() if k != "alt_detail"} for t in ("tumor", "normal")}, indent=2))
    for t in ("tumor",):
        print(json.dumps(report[t]["alt_detail"], indent=1))


if __name__ == "__main__":
    main()