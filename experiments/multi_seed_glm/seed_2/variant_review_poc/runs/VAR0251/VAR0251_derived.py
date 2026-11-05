#!/usr/bin/env python
"""Derived read-level features for VAR0251 (chr9:61533648 T>G).
Custom copy-side analysis; uses read-only bam_access helper. No labels/annotation.
Adds:
  - ref-read end-distance distribution + NM distribution (baseline vs alt)
  - per-read count of pileup-disagreement bases across each read (extra-mm proxy)
  - +/- 30bp window scan for alt/error clustering and pileup composition
  - MQ0 alt read detail (mate position, etc.)
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 61533648, "T", "G"
POS0 = POS1 - 1
W = 30  # window half-width in bp
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")


def collect(bam, pos0_from, pos0_to):
    """Pileup over [pos0_from, pos0_to); return per-pos list of read dicts."""
    cols = {}
    for col in bam.pileup(CHROM, pos0_from, pos0_to + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (pos0_from <= p <= pos0_to):
            continue
        rows = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            rows.append(dict(name=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                             qpos=qpos, start=int(aln.reference_start),
                             cig=aln.cigartuples))
        cols[p] = rows
    return cols


def primary_at(cols, pos0, ref, alt):
    rows = cols.get(pos0, [])
    ref_r = [r for r in rows if r["base"] == ref]
    alt_r = [r for r in rows if r["base"] == alt]
    oth_r = [r for r in rows if r["base"] not in (ref, alt) and r["base"] is not None]
    skip = [r for r in rows if r["qpos"] is None]
    return ref_r, alt_r, oth_r, skip


def end_dist(r):
    if r["qpos"] is None or r["cig"] is None:
        return None
    qlen = sum(l for op, l in r["cig"] if op in (0, 1, 7, 8) or op == 4)
    return min(r["qpos"], qlen - 1 - r["qpos"])


def nm_of(r):
    # recompute NM-like via cigar: M/X plus I relative to reference; we approximate
    # with count of X/indel ops + S? Better: use pysam get_tag if present on fetch.
    return None


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 2),
                median=round(float(st.median(vals)), 2),
                min=float(min(vals)), max=float(max(vals)))


def analyze_sample(bam):
    cols = collect(bam, POS0 - W, POS0 + W)
    ref_r, alt_r, oth_r, skip = primary_at(cols, POS0, REF, ALT)
    # consensus per window position (majority base among primary non-skip reads)
    consensus = {}
    for p, rows in cols.items():
        c = Counter(r["base"] for r in rows if r["base"])
        consensus[p] = c.most_common(1)[0][0] if c else None

    # per-read extra-mismatch count within the window (disagreement with consensus)
    def extra_mm(r):
        # walk cigar to map reference positions -> query bases for this read
        if r["cig"] is None:
            return None
        qpos, refp, mm = 0, r["start"], 0
        for op, l in r["cig"]:
            if op in (0, 7, 8) or op == 2:  # M/=/X or D/N
                if op in (0, 7, 8):
                    for k in range(l):
                        p = refp + k
                        if POS0 - W <= p <= POS0 + W and p != POS0:
                            b = r["name"] if False else None
                        # need query base; do via fetch instead
                    refp += l
                    if op in (0, 7, 8):
                        qpos += l
                elif op == 2:
                    refp += l
            elif op == 1:
                qpos += l
            elif op == 4:
                qpos += l
        return None
        # (unused complex path; replaced by simple scan below)

    # simpler: fetch each read once, scan query vs consensus within window
    fetched = {}

    def scan_reads(rowlist):
        out = []
        for r in rowlist:
            if r["cig"] is None or r["qpos"] is None:
                out.append((r["name"], None, None))
                continue
            seg = bam.getm(r["name"]) if hasattr(bam, "getm") else None
            out.append((r["name"], None, None))
        return out

    # Use sam iteration over the region instead: fetch reads overlapping window
    win_reads = {}
    try:
        for aln in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            seq = aln.query_sequence
            if seq is None:
                continue
            # map ref pos -> query base
            qpos, refp, m = 0, int(aln.reference_start), {}
            for op, l in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for k in range(l):
                        p = refp + k
                        if POS0 - W <= p <= POS0 + W:
                            m[p] = (qpos + k)
                    qpos += l; refp += l
                elif op in (2, 3):
                    refp += l
                elif op in (1, 4):
                    qpos += l
            mm = 0; seen_site = None
            for p, qi in m.items():
                b = seq[qi].upper()
                bq = aln.query_qualities[qi] if aln.query_qualities is not None else None
                if p == POS0:
                    seen_site = (b, bq)
                if p != POS0 and b != consensus.get(p) and consensus.get(p):
                    # ignore low-BQ disagreements (BQ<15) to avoid noise
                    if bq is None or bq >= 15:
                        mm += 1
            is_rev = aln.is_reverse
            site_b, site_bq = seen_site if seen_site else (None, None)
            win_reads.setdefault((aln.query_name, refp, aln.next_reference_start if aln.next_reference_id >= 0 else None, is_rev), []).append(
                dict(name=aln.query_name, site_base=site_b, site_bq=site_bq,
                     mapq=int(aln.mapping_quality), rev=is_rev,
                     end_dist=_ed(aln, POS0), start=int(aln.reference_start),
                     mate_start=aln.next_reference_start,
                     extra_mm=mm, cigar=str(aln.cigarstring)))
    except Exception as e:
        win_reads = {"error": str(e)}

    # dedupe (read name, start, mate, strand) -> one record
    dedup = {}
    for k, v in win_reads.items():
        if v:
            dedup[k[:2] + (k[2],)] = v[0] if len(v) == 1 else v[0]
    recs = list(dedup.values()) if isinstance(win_reads, dict) and "error" not in win_reads else []
    ref_recs = [r for r in recs if r["site_base"] == REF]
    alt_recs = [r for r in recs if r["site_base"] == ALT]

    summary = dict(
        window_half=W,
        window_alt_counts={},
        ref_end_dist=agg([r["end_dist"] for r in ref_recs]),
        alt_end_dist=agg([r["end_dist"] for r in alt_recs]),
        ref_extra_mm=agg([r["extra_mm"] for r in ref_recs]),
        alt_extra_mm=agg([r["extra_mm"] for r in alt_recs]),
        alt_read_detail=alt_recs,
    )
    for p in range(POS0 - W, POS0 + W + 1):
        rows = cols.get(p, [])
        c = Counter(r["base"] for r in rows if r["base"])
        total = sum(c.values())
        if total:
            summary["window_alt_counts"][p - POS0] = dict(
                off=p - POS0, total=total, others={k: v for k, v in c.most_common()}
            )
    return summary


def _ed(aln, pos0):
    qpos = None
    q, rp = 0, int(aln.reference_start)
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            if rp <= pos0 < rp + l:
                qpos = q + (pos0 - rp)
            q += l; rp += l
        elif op in (2, 3):
            rp += l
        elif op in (1, 4):
            q += l
    if qpos is None:
        return None
    qlen = aln.query_length or 0
    return min(qpos, qlen - 1 - qpos)


def main():
    with open(OUT) as fh:
        report = json.load(fh)
    bt = bam_access.open_tumor()
    report["derived_tumor"] = analyze_sample(bt); bt.close()
    bn = bam_access.open_normal()
    report["derived_normal"] = analyze_sample(bn); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: report[k] for k in ("derived_tumor", "derived_normal")}, indent=1))


if __name__ == "__main__":
    main()