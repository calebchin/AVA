#!/usr/bin/env python
"""Custom deeper read-level views for VAR0194 chr6:152157933 G>T.
Derived from the shared extractor pattern; uses only the alignment files
via bam_access. Written by the VARIANT-ADJUDICATION agent in its own dir."""
import sys, os, json, statistics as st
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr6", 152157933, "G", "T"
POS0 = POS1 - 1

def mismatch_positions(aln, ref_seq_window, win_start0):
    """Return (nm_tag, [1-based offsets within read of mismatches vs window ref])"""
    offsets = []
    if aln.query_sequence is None:
        return None, offsets
    for pr in aln.get_aligned_pairs(matches_only=False):
        pass
    # simpler: walk cigar
    qpos = 0
    rpos = aln.reference_start
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    if aln.cigartuples is None:
        return nm, offsets
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):  # M
            for i in range(ln):
                rr = rpos + i
                if win_start0 <= rr < win_start0 + len(ref_seq_window):
                    qb = aln.query_sequence[qpos + i].upper()
                    rb = ref_seq_window[rr - win_start0]
                    if qb != rb:
                        offsets.append((rr - POS0, qb, rb))  # offset rel to variant pos0
            qpos += ln
            rpos += ln
        elif op in (2, 3):  # D, N
            rpos += ln
        elif op in (1, 4):  # I, S
            qpos += ln
        elif op == 5:
            pass
        elif op == 6:
            rpos += ln; qpos += ln
    return nm, offsets


def window_ref_consensus(bam, half=60):
    """Build reference of window from pileup consensus (majority base per column)."""
    lo, hi = POS0 - half, POS0 + half
    counts = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            c[b] = c.get(b, 0) + 1
        counts[col.reference_pos] = c
    seq = {}
    for p, c in counts.items():
        if not c:
            continue
        best = max(c.items(), key=lambda kv: (kv[1], kv[0]))
        seq[p] = best[0]
    return seq, counts


def analyze(bam, label, half=60):
    lo, hi = POS0 - half, POS0 + half + 1
    cons, counts = window_ref_consensus(bam, half)
    win_seq = "".join(cons.get(p, "*") for p in range(lo, hi))
    n_mismatched_reads = 0
    read_recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            base = aln.query_sequence[q].upper() if (q is not None and aln.query_sequence is not None) else None
            nm, mm = mismatch_positions(aln, win_seq, lo)
            rec = dict(
                name=aln.query_name, base=base, is_rev=aln.is_reverse,
                mapq=aln.mapping_quality,
                bq=int(aln.query_qualities[q]) if (q is not None and aln.query_qualities) else None,
                nm_in_window=len(mm),
                nm_tag=nm,
                read_len=aln.query_length,
                dup=aln.is_duplicate,
                start=int(aln.reference_start),
                mismatches=[[o + 1, a, r] for (o, a, r) in mm],  # rel to variant pos, 1-based signed
            )
            read_recs.append(rec)
    out = dict()
    out["window_consensus_mismatches_per_read"] = sorted(
        (r["nm_in_window"] for r in read_recs if r["base"] is not None))
    alt_reads = [r for r in read_recs if r["base"] == ALT]
    ref_reads = [r for r in read_recs if r["base"] == REF]
    out["alt_reads_detail"] = alt_reads
    out["ref_mm_dist"] = {}
    for r in ref_reads:
        out["ref_mm_dist"][r["nm_in_window"]] = out["ref_mm_dist"].get(r["nm_in_window"], 0) + 1
    # mate support: check mate over this locus for alt reads
    mate_support = []
    for r in alt_reads:
        found = None
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr2 in col.pileups:
                a2 = pr2.alignment
                if a2.query_name == r["name"] and a2.is_read2 != (not r["is_rev"]):  # rough
                    pass
        # explicit fetch of read + mate
        for aln2 in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln2.query_name == r["name"]:
                q = None
                if aln2.query_sequence:
                    # find ref offset of variant in this alignment
                    qpos_of_var = None
                    qp = 0
                    rp = aln2.reference_start
                    if aln2.cigartuples:
                        for op, ln in aln2.cigartuples:
                            if op in (0, 7, 8):
                                if rp <= POS0 < rp + ln:
                                    qpos_of_var = qp + (POS0 - rp)
                                    break
                                qp += ln; rp += ln
                            elif op in (2, 3):
                                rp += ln
                            elif op in (1, 4):
                                qp += ln
                    if qpos_of_var is not None and qpos_of_var < len(aln2.query_sequence):
                        q = dict(
                            which=("r2" if aln2.is_read2 else "r1"),
                            base=aln2.query_sequence[qpos_of_var].upper(),
                            bq=int(aln2.query_qualities[qpos_of_var]) if aln2.query_qualities else None,
                            rev=aln2.is_reverse, mapq=aln2.mapping_quality,
                            dup=aln2.is_duplicate)
        mate_support.append(dict(name=r["name"], **{"mate_or_self": q}))
    out["alt_mate_check"] = mate_support
    # reads whose base at site is other
    out["other_reads_detail"] = [r for r in read_recs if r["base"] not in (REF, ALT) and r["base"] is not None]
    # column counts around site: show any nearby polymorphic signal
    poly = []
    for p in range(POS0 - 30, POS0 + 31):
        c = counts.get(p, {})
        tot = sum(c.values())
        for b, n in c.items():
            if tot >= 8 and n / tot < 0.85:
                poly.append(dict(pos=p - POS0 + 1, base=b, n=n, tot=tot, frac=round(n / tot, 3)))
    out["nearby_minor_alleles_30bp"] = poly
    return out

res = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    res[label] = analyze(bam, label)
    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json"), "w") as fh:
    json.dump(res, fh, indent=2)

# concise printout
for label in ("tumor", "normal"):
    r = res[label]
    print(f"== {label} ==")
    print("ref-read in-window mismatch-count distribution:", r["ref_mm_dist"])
    for a in r["alt_reads_detail"]:
        print("ALT read:", {k: v for k, v in a.items() if k != "mismatches"},
              "mismatch_offsets(rel pos, alt_base, ref_base):", a["mismatches"])
    print("mate check:", r["alt_mate_check"])
    print("other-base reads:", len(r["other_reads_detail"]))
    for o in r["other_reads_detail"][:10]:
        print("   ", {k: v for k, v in o.items() if k != "mismatches"}, o["mismatches"])
    print("nearby minor alleles (frac<0.85, depth>=8, +/-30bp):", r["nearby_minor_alleles_30bp"][:30])