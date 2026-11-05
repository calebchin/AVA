#!/usr/bin/env python
"""VAR0325 custom read-level probe (agent-modified copy of the shared extractor).

Changes vs the shared /scripts/extract_pileup_features.py:
  * Adds a flanking-window scan (chr18:136304-136364) listing, per position, the
    tumor and normal base counts, so any ADDITIONAL tumor-specific divergence
    (context artifact) would be visible.
  * Scans all overlapping reads' CIGARs for indels/skips anchored within +-20 bp
    of the candidate position (indel-alignment shift is a classic cause of a
    "homozygous" apparent SNV).
  * For tumor reads at the site: records read length, query position of the
    variant, NM, and whether the aligned CIGAR contains any I/D/S/H.
  * Uses normal-consensus bases as a reference proxy ONLY for read-level context
    checks (no external annotation sought).
Evidence only; no verdict.
"""
import os, sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr18", 136334, "G", "A"
POS0 = POS1 - 1
W = 30  # flank half-width for pileup scan (+ center)
IND = 20  # +-bp window for CIGAR indel anchoring


def pileup_counts(bam, lo0, hi0):
    """per-position base -> count (primary, any BQ) over [lo0, hi0)."""
    out = {}
    for col in bam.pileup(CHROM, lo0, hi0, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < lo0 or p >= hi0:
            continue
        cnt = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                cnt["*del*"] = cnt.get("*del*", 0) + 1
                continue
            b = a.query_sequence[pr.query_position].upper()
            cnt[b] = cnt.get(b, 0) + 1
        out[p] = cnt
    return out


def cigar_indels(bam, lo0, hi0, anchor):
    """List (qname-class-free) indel/skip events anchored near anchor."""
    events = []
    for aln in bam.fetch(CHROM, lo0, hi0):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        rpos = aln.reference_start
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                rpos += ln
            elif op in (2, 3):  # D or N
                events.append(dict(kind="D" if op == 2 else "N", start=rpos, length=ln))
                rpos += ln
            elif op == 1:
                events.append(dict(kind="I", start=rpos, length=ln))
            elif op == 4:
                events.append(dict(kind="S", start=rpos, length=ln))
            elif op == 5:
                events.append(dict(kind="H", start=rpos, length=ln))
    return [e for e in events if abs(e["start"] - anchor) <= IND]


def site_reads(bam):
    rows = []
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
            qlen = a.query_length or len(a.query_sequence)
            cig = a.cigartuples or []
            rows.append(dict(
                base=a.query_sequence[pr.query_position].upper(),
                bq=int(a.query_qualities[pr.query_position]),
                mq=int(a.mapping_quality),
                rev=bool(a.is_reverse),
                qpos=pr.query_position, qlen=qlen,
                dist_to_start=pr.query_position,
                dist_to_end=qlen - 1 - pr.query_position,
                nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                has_indel=any(op in (1, 2, 3) for op, _ in cig),
            ))
    return rows


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    report = dict(variant_id="VAR0325", locus=f"{CHROM}:{POS1}", custom_features=True)
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    lo0, hi0 = POS0 - W, POS0 + W + 1

    tc = pileup_counts(bt, lo0, hi0)
    nc = pileup_counts(bn, lo0, hi0)
    divergent = []
    for p in range(lo0, hi0):
        t, n = tc.get(p, {}), nc.get(p, {})
        tn = sum(v for k, v in t.items() if k != "*del*")
        nn = sum(v for k, v in n.items() if k != "*del*")
        if tn and nn:
            for b in set(list(t) + list(n)):
                if b == "*del*":
                    continue
                tf, nf = t.get(b, 0) / tn, n.get(b, 0) / nn
                if abs(tf - nf) > 0.35 and min(tf, nf) > 0.05 and tn >= 8:
                    divergent.append(dict(pos=p + 1, base=b,
                                          tumor_frac=round(tf, 3), tumor_n=tn,
                                          normal_frac=round(nf, 3), normal_n=nn))
    report["window_pos_divergent"] = divergent

    report["tumor_cigar_events_near"] = cigar_indels(bt, POS0 - 80, POS0 + 80, POS0)
    report["normal_cigar_events_near"] = cigar_indels(bn, POS0 - 80, POS0 + 80, POS0)

    tr, nr = site_reads(bt), site_reads(bn)
    ta = [r for r in tr if r["base"] == ALT]
    report["tumor_site_custom"] = dict(
        n=len(tr), alt=len(ta), ref=sum(1 for r in tr if r["base"] == REF),
        nm_hist={str(v): sum(1 for r in ta if r["nm"] == v) for v in sorted({r["nm"] for r in ta})},
        bq=agg([r["bq"] for r in ta]), mq=agg([r["mq"] for r in ta]),
        dist_to_start=agg([r["dist_to_start"] for r in ta]),
        dist_to_end=agg([r["dist_to_end"] for r in ta]),
        reads_with_indel_in_cigar=sum(1 for r in ta if r["has_indel"]),
        read_len=agg([r["qlen"] for r in tr]),
        fwd=agg([r["dist_to_start"] for r in ta if not r["rev"]]),
        rev=agg([r["dist_to_end"] for r in ta if r["rev"]]),
    )
    report["normal_site_custom"] = dict(
        n=len(nr), ref=sum(1 for r in nr if r["base"] == REF),
        alt=sum(1 for r in nr if r["base"] == ALT),
        nm_hist={str(v): sum(1 for r in nr if r["nm"] == v) for v in sorted({r["nm"] for r in nr})},
        bq=agg([r["bq"] for r in nr if r["base"] == REF]),
        read_len=agg([r["qlen"] for r in nr]),
    )
    bt.close(); bn.close()

    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0325/custom_probe.json"
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps(report, indent=2)[:6000])


if __name__ == "__main__":
    main()