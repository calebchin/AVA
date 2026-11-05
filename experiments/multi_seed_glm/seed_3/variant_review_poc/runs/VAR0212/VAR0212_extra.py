#!/usr/bin/env python
"""Supplementary read-level checks for VAR0212 (chr6:67381711 A>G), derived
from a copy of extract_pileup_features.py. Adds, for TUMOR and NORMAL:
 1) local background mismatch rate: per-column (pos +/- 30bp) counts of bases
    disagreeing with the column consensus at BQ>=30, MQ>=20 (error-proxy rate)
 2) the same-window rate for the specific alt-base transition pattern (any
    base -> alt) to see whether A->G errors are unusually frequent nearby
 3) overlapping-fragment check: whether the two alt reads sharing
    ref_start=67381629 are the two ends of the same fragment (not independent)
 4) consensus context around the site (pos-3..pos+3)
Writes VAR0212_extra.json in this directory.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr6", 67381711, "A", "G"
POS0 = POS - 1
W = 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0212_extra.json")

def column_stats(bam, label):
    """Per-column consensus + mismatch counts over [POS0-W, POS0+W+1)."""
    cols = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        obs = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.mapping_quality < 20:
                continue
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else 0
            if bq < 30:
                continue
            obs.append(aln.query_sequence[pr.query_position].upper())
        if len(obs) < 10:
            cols.append(dict(pos=p + 1, depth=len(obs), consensus=None, mismatches=None,
                             to_alt=None, mm_rate=None))
            continue
        counts = {}
        for b in obs:
            counts[b] = counts.get(b, 0) + 1
        cons = max(counts, key=counts.get)
        mm = sum(c for b, c in counts.items() if b != cons)
        to_alt = counts.get(ALT, 0) if cons != ALT else 0
        cols.append(dict(pos=p + 1, depth=len(obs), consensus=cons, mismatches=mm,
                         to_alt=to_alt, mm_rate=round(mm / len(obs), 5)))
    return cols

def summarize(cols):
    window = [c for c in cols if c["consensus"] is not None]
    center = [c for c in cols if c["pos"] == POS and c["consensus"] is not None][0]
    # background sites = columns whose consensus != center-consensus context is
    # arbitrary; just report stats across all columns except the candidate itself
    rates = [c["mm_rate"] for c in window if c["pos"] != POS]
    to_alt_total = sum(c["to_alt"] for c in window if c["pos"] != POS)
    denom = sum(c["depth"] for c in window if c["pos"] != POS)
    return dict(
        n_sites=len(window),
        center_pos=POS, center_consensus=center["consensus"],
        center_depth=center["depth"], center_mm=center["mismatches"],
        center_to_alt=center["to_alt"], center_mm_rate=center["mm_rate"],
        median_mm_rate=round(st.median(rates), 5) if rates else None,
        max_mm_rate=max(rates) if rates else None,
        window_alt_allele_bps=to_alt_total,
        window_total_bps=denom,
        window_alt_rate=round(to_alt_total / denom, 6) if denom else None,
        alt_site_consensus=center["consensus"] == ALT,
    )

def fragment_check(bam):
    """For alt reads sharing a ref_start, report mate info to test overlap."""
    out = []
    pos0 = POS - 1
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if (aln.is_secondary or aln.is_supplementary or aln.is_duplicate
                    or aln.is_qcfail or pr.query_position is None):
                continue
            base = aln.query_sequence[pr.query_position].upper()
            if base != ALT:
                continue
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
        # full pass below for alt reads only
            nm = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                pass
            other = []
            cig_ref = aln.reference_start
            seq = aln.query_sequence
            quals = aln.query_qualities
            if cig_ref is not None and seq:
                for qp in range(len(seq)):
                    rp = cig_ref + qp
                    if rp == pos0:
                        continue
                    if aln.cigartuples:
                        # approximate: skip positions inside deletions is complex;
                        # use get_reference_positions if available
                        pass
                try:
                    rpos = aln.get_reference_positions()
                    for qp, rp in enumerate(rpos):
                        if rp is None or rp == pos0:
                            continue
                        b = seq[qp].upper()
                        refq = quals[qp] if quals is not None else 0
                        if b in "ACGT":
                            other.append((rp + 1, b, refq))
                except Exception:
                    pass
            out.append(dict(name=aln.query_name, ref_start=aln.reference_start,
                            start=int(cig_ref), strand="-" if aln.is_reverse else "+",
                            bq=bq, nm=nm,
                            mate_start=None if aln.next_reference_start is None else aln.next_reference_start,
                            cigar=aln.cigarstring,
                            extra_nonref_bases=other[:20],
                            n_extra_nonref=len(other)))
    # group: two reads with same ref_start
    same_start = {}
    for r in out:
        same_start.setdefault(r["ref_start"], []).append(r)
    return dict(alt_reads=out, ref_start_groups={str(k): len(v) for k, v in same_start.items()})

res = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cols = column_stats(bam, label)
    frag = fragment_check(bam)
    # context around the site: consensus bases at pos-3..pos+3
    ctx = {c["pos"]: c["consensus"] for c in cols if c["consensus"] and abs(c["pos"] - POS) <= 3}
    res[label] = dict(summary=summarize(cols), fragment=frag, context=ctx)
    bam.close()

with open(OUT, "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps({k: {"summary": v["summary"]} for k, v in res.items()}, indent=2))
print(json.dumps(res["tumor"]["context"], indent=2))
print("alt-read fragments (tumor):")
for r in res["tumor"]["fragment"]["alt_reads"]:
    print(" ", r["ref_start"], r["strand"], "nm=", r["nm"], "cigar=", r["cigar"],
          "mate_start=", r["mate_start"], "n_extra_nonref=", r["n_extra_nonref"],
          "extra=", r["extra_nonref_bases"][:6])