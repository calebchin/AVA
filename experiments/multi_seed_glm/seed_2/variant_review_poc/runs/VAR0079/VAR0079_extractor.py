#!/usr/bin/env python
"""VAR0079 modified extractor copy (works only in runs/VAR0079).

Based on the shared extract_pileup_features.py; same core profile_sample()
(imported, unmodified). Adds an "extended" section:
  - all-read T scan at the locus (incl. dup/secondary, any BQ) in tumor+normal
  - read1/read2 + mate evidence for alt reads
  - window error profile: per-position mismatch rate vs read-derived consensus,
    to test whether chr8:52328800 is an error hotspot
  - per-alt-read mismatch positions and BQs in +-30bp
  - local consensus context (homopolymer / low-complexity check)
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr8", 52328800, "G", "T"
POS0 = POS1 - 1
FLANK = 60
WORKDIR = os.path.dirname(os.path.abspath(__file__))


def window_reads(bam):
    out = []
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        out.append(aln)
    return out


def base_at(aln, pos0):
    """(base, bq) at reference position pos0, or (None, None)."""
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if refpos == pos0:
            if aln.query_sequence is None:
                return None, None
            return aln.query_sequence[qpos].upper(), (
                int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None)
    return None, None


def per_read_mismatches(aln, consensus):
    mm = []
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if refpos in consensus and aln.query_sequence is not None:
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            if b != consensus[refpos]:
                mm.append((refpos - POS0, b, bq))
    return mm


def extended():
    res = {}
    # ---------- tumor ----------
    bt = bam_access.open_tumor()
    allt = []
    for aln in bt.fetch(CHROM, POS0, POS0 + 1):
        if aln.query_sequence is None:
            continue
        b, bq = base_at(aln, POS0)
        if b is None:
            continue
        allt.append(dict(name=aln.query_name, base=b,
                         bq=bq, mapq=int(aln.mapping_quality),
                         rev=bool(aln.is_reverse), r1=bool(aln.is_read1),
                         dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                         supp=bool(aln.is_supplementary), qc_fail=bool(aln.is_qcfail),
                         mate_rev=bool(aln.mate_is_reverse),
                         start=int(aln.reference_start)))
    bt.close()

    # all-read T scan at the locus (PRIMARY reads only in evidence.json; here ALL)
    t_all = [r for r in allt if r["base"] == ALT]
    t_all_primary = [r for r in t_all if not (r["dup"] or r["sec"] or r["supp"] or r["qc_fail"])]
    res["tumor_locus_all_reads"] = dict(
        n_overlapping=len(allt),
        alt_any_flag=len(t_all),
        alt_primary_all_bq=len(t_all_primary),
        alt_bq_list=[r["bq"] for r in t_all],
        alt_read1=sum(1 for r in t_all_primary if r["r1"]),
        alt_read2=sum(1 for r in t_all_primary if not r["r1"]),
        alt_mate_rev=[r["mate_rev"] for r in t_all_primary],
        alt_detail=[{k: r[k] for k in ("bq", "rev", "r1", "start")} for r in t_all_primary],
    )
    # fraction of T calls restricted to read1 vs read2 among ALL alt reads
    res["tumor_T_by_pair"] = dict(
        alt_read1_any=len([r for r in t_all if r["r1"] and not (r["dup"] or r["sec"] or r["supp"] or r["qc_fail"])]),
        alt_read2_any=len([r for r in t_all if (not r["r1"]) and not (r["dup"] or r["sec"] or r["supp"] or r["qc_fail"])]))

    # ---------- window error profile (tumor) ----------
    bt = bam_access.open_tumor()
    win = window_reads(bt)
    bt.close()
    # read-derived consensus over the window using only Q>=30 calls
    calls = defaultdict(list)  # pos0 -> list of (base, bq)
    for aln in win:
        if aln.query_sequence is None:
            continue
        for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
            if POS0 - FLANK <= refpos <= POS0 + FLANK:
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
                calls[refpos].append((aln.query_sequence[qpos].upper(), bq))
    consensus = {}
    for p, cs in calls.items():
        hi = [b for b, q in cs if q >= 30]
        if len(hi) >= 5:
            b, n = Counter(hi).most_common(1)[0]
            if n / len(hi) >= 0.9:
                consensus[p] = b
    # per-position stats among primary reads
    prof = {}
    for aln in win:
        if aln.query_sequence is None:
            continue
        for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
            if refpos not in consensus:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            d = prof.setdefault(refpos - POS0, dict(n=0, mm=0, t_mm=0, base_amb=0))
            d["n"] += 1
            if b != consensus[refpos]:
                d["mm"] += 1
                if b == ALT:
                    d["t_mm"] += 1
                if bq is not None and bq < 20:
                    d["base_amb"] += 1
    mismatch_rates = {off: (round(d["mm"] / d["n"], 4), d["n"]) for off, d in sorted(prof.items()) if d["n"] >= 20}
    res["window_consensus"] = "".join(consensus.get(POS0 + o, "N") for o in range(-10, 11))
    res["window_context_center"] = consensus.get(POS0, "N")
    res["locus_mm_rate"] = mismatch_rates.get(0)
    other = [v[0] for k, v in mismatch_rates.items() if k != 0]
    res["neighbor_mm_rate_median"] = round(st.median(other), 5) if other else None
    res["neighbor_mm_rate_max"] = round(max(other), 5) if other else None
    res["positions_with_mm_rate_ge_half_locus"] = sorted(k for k, (r_, n_) in mismatch_rates.items() if k != 0 and r_ >= mismatch_rates.get(0, (9, 9))[0])
    # alt reads' mismatch positions in window
    res["alt_read_mismatches"] = []
    for aln in win:
        if base_at(aln, POS0)[0] != ALT:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except (KeyError, TypeError):
            nm = None
        res["alt_read_mismatches"].append(
            dict(start=int(aln.reference_start), rev=bool(aln.is_reverse),
                 r1=bool(aln.is_read1), len_q=aln.query_length, nm=nm,
                 mm=[list(x) for x in per_read_mismatches(aln, consensus)]))

    # ---------- normal: all-read T scan ----------
    bn = bam_access.open_normal()
    alln = []
    for aln in bn.fetch(CHROM, POS0, POS0 + 1):
        if aln.query_sequence is None:
            continue
        b, bq = base_at(aln, POS0)
        if b is None:
            continue
        alln.append(dict(base=b, bq=bq, dup=bool(aln.is_duplicate),
                         sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                         qc_fail=bool(aln.is_qcfail)))
    bn.close()
    res["normal_locus_all_reads"] = dict(
        n_overlapping=len(alln),
        alt_any_flag=len([r for r in alln if r["base"] == ALT]),
        alt_primary_all_bq=len([r for r in alln if r["base"] == ALT and not (r["dup"] or r["sec"] or r["supp"] or r["qc_fail"])]),
        bq_distribution=sorted(Counter(r["bq"] for r in alln).items())[:40],
    )
    # normal window error profile at locus (background mismatch rate)
    bn = bam_access.open_normal()
    wnn = window_reads(bn)
    bn.close()
    nn = 0
    nmm = 0
    for aln in wnn:
        b, _ = base_at(aln, POS0)
        if b is None:
            continue
        nn += 1
        if b != REF:
            nmm += 1
    res["normal_locus_nonG_even_lowbq"] = dict(n=nn, non_ref=nmm)

    return res


def main():
    src = os.path.join(WORKDIR, "evidence.json")
    with open(src) as fh:
        report = json.load(fh)
    report["extended"] = extended()
    with open(src, "w") as fh:
        json.dump(report, fh, indent=2)
    e = report["extended"]
    print(json.dumps({k: v for k, v in e.items() if k != "alt_read_mismatches"}, indent=2))
    print("alt_read_mismatches:", json.dumps(e["alt_read_mismatches"], indent=2))


if __name__ == "__main__":
    main()