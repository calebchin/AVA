#!/usr/bin/env python
"""Extra read-level features for VAR0094 chr3:10018523 T>C.

Copied from the shared extract_pileup_features.py (unmodified shared script) and
extended with custom context probes:
  1. local reference context +/-15 bp (from a well-aligned read, to spot
     homopolymer / low-complexity / T-run error-prone context)
  2. read-end clustering at this locus generally: distribution of end_dist for
     ALL primary reads (does the pileup sit at the tail of many reads?)
  3. nearby minor-allele noise: for every window position pos-10..pos+10, count
     of non-consensus bases (error/variant cluster check)
  4. alt-read identity: read qnames, mate/fragment info, full mismatch positions
     per alt read (is NM=1 exactly the variant base?), CIGAR tail clipping
  5. per-window non-consensus breakdown by strand and end_dist (are C errors
     near read ends systematic?)
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr3", 10018523 - 1
POS1 = 10018523

def fetch_reads(bam, chrom=CHROM, start=POS0, end=POS0 + 1):
    out = []
    for col in bam.pileup(chrom, start, end, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != start:
            continue
        for pr in col.pileups:
            out.append(pr)
    return out

def aln_mismatch_positions(aln):
    """Return list of (ref_pos0, query_base, ref_base) mismatches vs aligned ref."""
    mm = []
    if aln.cigartuples is None or aln.query_sequence is None:
        return mm
    qseq = aln.query_sequence.upper()
    refseq = aln.get_reference_sequence().upper() if hasattr(aln, "get_reference_sequence") else None
    qpos = 0
    rpos = aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(ln):
                mm.append((rpos, qseq[qpos], None))
                qpos += 1; rpos += 1
        elif op == 1:
            qpos += ln
        elif op == 2 or op == 3:
            rpos += ln
        elif op == 4:
            qpos += ln
    return mm

def window_profile(bam, qname_pick=None):
    """Per-position non-consensus counts in pos-10..pos+10, plus read-end clustering."""
    win = {}
    for p in range(POS0 - 10, POS0 + 11):
        cols = fetch_reads(bam, start=p, end=p + 1)
        if not cols:
            win[p] = None
            continue
        cnt = Counter(); enddists = []; strand = Counter()
        n = 0
        for pr in cols:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            cnt[base] += 1; n += 1
            strand[base if aln.is_reverse else "F" + base] += 0
            qlen = aln.query_length or len(aln.query_sequence)
            enddists.append(min(pr.query_position, qlen - 1 - pr.query_position))
            if aln.is_reverse:
                strand["rev_" + base] += 1
            else:
                strand["fwd_" + base] += 1
        cons = cnt.most_common(1)[0]
        minor = dict(cnt)
        minor.pop(cons[0], None)
        win[p] = dict(pos0=p, n=n, consensus=cons[0], cons_count=cons[1],
                      minor_total=n - cons[1],
                      minor_by_base=dict(minor),
                      end_dist_nearing_end=sum(1 for d in enddists if d <= 10),
                      rev_minor=sum(1 for k, v in strand.items() if k.startswith("rev_") for b in [k[4:]] for vv in [v] if False) if False else sum(v for k, v in strand.items() if k.startswith("rev_") and k != "rev_" + cons[0]),
                      fwd_minor=sum(v for k, v in strand.items() if k.startswith("fwd_") and k != "fwd_" + cons[0]))
    return win

def context_report(bam):
    prs = fetch_reads(bam)
    # pick a high-mapq, mid-read read for context
    best = None
    for pr in prs:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.mapping_quality < 50:
            continue
        qlen = aln.query_length
        d = min(qpos, qlen - 1 - qpos)
        if best is None or d > best[0]:
            best = (d, pr)
    if best is None:
        return None
    _, pr = best
    aln = pr.alignment
    qpos = pr.query_position
    qseq = aln.query_sequence.upper()
    lo, hi = max(0, qpos - 15), qpos + 16
    ctx = dict(
        window_seq=qseq[lo:hi],
        left_of_site=qseq[max(0, qpos - 10):qpos],
        right_of_site=qseq[qpos + 1:qpos + 11],
        mapq=aln.mapping_quality,
        nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
    )
    return ctx

def alt_read_detail(bam):
    rows = []
    for pr in fetch_reads(bam):
        aln = pr.alignment
        if pr.query_position is None:
            base = None
        else:
            base = aln.query_sequence[pr.query_position].upper()
        if base != "C":
            continue
        if aln.is_secondary or aln.is_supplementary:
            continue
        mm = []
        try:
            # explicit base-by-base comparison using the read's MD-like info
            from scipy import __version__ as _v  # noqa
        except Exception:
            pass
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mm = []
        for p in aln.get_aligned_pairs(with_seq=True):
            qi, ri, rb = p[1], p[0], p[2]
            if qi is None or rb is None:
                continue
            if qi >= len(aln.query_sequence):
                continue
            qb = aln.query_sequence[qi].upper()
            if qb != rb.upper():
                mm.append((ri, qb, rb.upper()))
        cig = aln.cigartuples or []
        tailclip = sum(l for op, l in cig if op in (4,))
        rows.append(dict(
            qname=aln.query_name,
            strand="-" if aln.is_reverse else "+",
            mapq=aln.mapping_quality,
            bq=int(aln.query_qualities[pr.query_position]),
            qpos0=pr.query_position,
            qlen=aln.query_length,
            end_dist=min(pr.query_position, aln.query_length - 1 - pr.query_position),
            ref_start=int(aln.reference_start),
            mate_ref_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
            read1=bool(aln.is_read1), read2=bool(aln.is_read2),
            dup=bool(aln.is_duplicate), proper_pair=bool(aln.is_proper_pair),
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            mismatches=[(p[2] + 1, q, r) for (r0, q, r), p in zip(mm, mm)],  # placeholder
            md=md,
            cigar=str(cig),
            softclip_total=tailclip,
        ))
        rows[-1]["mismatches"] = mm
    return rows

def end_dist_hist(bam):
    dd = Counter()
    for pr in fetch_reads(bam):
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        d = min(qpos, qlen - 1 - qpos)
        dd[d] += 1
    return dict(dd)

def main():
    report = dict(variant_id="VAR0094", locus="chr3:10018523", type="custom_context_probe")
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        try:
            s = dict()
            s["context"] = context_report(bam)
            s["window"] = window_profile(bam)
            s["alt_reads_detail"] = alt_read_detail(bam)
            s["end_dist_hist_all_reads"] = end_dist_hist(bam)
            report[tag] = s
        finally:
            bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0094/custom_probe.json", "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    # console summary
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"== {tag} context: left={s['context']['left_of_site']} SITE right={s['context']['right_of_site']}")
        print(f"   end_dist_hist={s['end_dist_hist_all_reads']}")
        for r in s["alt_reads_detail"]:
            print(f"   alt read {r['qname']} {r['strand']} mapq={r['mapq']} bq={r['bq']} qpos={r['qpos0']}/{r['qlen']} "
                  f"end_dist={r['end_dist']} dup={r['dup']} r1={r['read1']} r2={r['read2']} "
                  f"mate_start={r['mate_ref_start']} cigar={r['cigar']} md={r['md']} nm={r['nm']} "
                  f"nmismatches={len(r['mismatches'])} mm={[(a, q + '>' + (o or '?')) for a, q, o in r['mismatches']][:10]}")
        for p, w in s["window"].items():
            if w is None:
                print(f"   win {p}: no data")
            else:
                print(f"   win {p}: n={w['n']} cons={w['consensus']}/{w['cons_count']} minor={w['minor_by_base']} "
                      f"end<=10: {w['end_dist_nearing_end']}")

if __name__ == "__main__":
    main()