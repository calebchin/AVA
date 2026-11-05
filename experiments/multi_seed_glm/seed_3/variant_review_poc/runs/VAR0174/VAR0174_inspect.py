#!/usr/bin/env python
"""Custom per-read inspection for VAR0174 chr8:95423640 C>T.
Derived features only from the two alignment files:
  - full pileup column detail (all primary reads)
  - per-read quality profile around the variant position
  - per-read mismatch spectrum (needs consensus reference from depth; we use
    the read-vs-ref-base comparison across a +-25 window by cross-sample majority)
  - mate/start/overlap information
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
from collections import Counter

CHROM, POS1, REF, ALT = "chr8", 95423640, "C", "T"
POS0 = POS1 - 1
WIN = 25  # window for mismatch-spectrum analysis
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0174_extra.json")


def collect(bam):
    """Return per-read records at the variant position plus column consensus map for the window."""
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            e = dict(qname=aln.query_name, mapq=int(aln.mapping_quality),
                     is_rev=aln.is_reverse, ref_start=int(aln.reference_start),
                     mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                     mate_rev=(aln.mate_is_reverse if aln.next_reference_start is not None else None),
                     is_dup=aln.is_duplicate, is_supp=aln.is_supplementary, is_sec=aln.is_secondary,
                     proper=aln.is_proper_pair, cig=aln.cigarstring)
            if qpos is not None and aln.query_sequence is not None:
                seq = aln.query_sequence.upper()
                quals = aln.query_qualities
                e.update(base=seq[qpos],
                         bq=(int(quals[qpos]) if quals is not None else None),
                         qpos=qpos, qlen=len(seq),
                         end_dist=min(qpos, len(seq) - 1 - qpos),
                         avg_read_bq=(round(float(sum(quals) / len(quals)), 1) if quals is not None else None),
                         seq=seq, quals=quals)
            else:
                e.update(base=None, bq=None, qpos=None, note="del_or_skip")
            recs.append(e)
    return recs


def window_consensus(bam):
    """Majority base per reference position in [+/-WIN] using well-aligned primary reads."""
    lo, hi = POS0 - WIN, POS0 + WIN
    per_col = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        per_col[rp] = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            quals = aln.query_qualities
            if quals is not None and int(quals[qpos]) < 20:
                continue  # high-confidence consensus only
            per_col[rp][aln.query_sequence[qpos].upper()] += 1
    cons = {}
    for rp, c in per_col.items():
        if c:
            b, n = c.most_common(1)[0]
            cons[rp] = (b, n, sum(c.values()))
    return cons


def analyze(bam, label):
    recs = collect(bam)
    cons = window_consensus(bam)
    prim = [r for r in recs if r.get("qpos") is not None and not (r["is_dup"] or r["is_sec"] or r["is_supp"])]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    out = dict(label=label, n_prim=len(prim), n_ref_reads=len(ref_r), n_alt_reads=len(alt_r))
    # BQ distribution at the site
    bqs = sorted(r["bq"] for r in prim)
    out["bq_distribution_site"] = {str(k): v for k, v in Counter(bqs).items()}
    # strand vs low BQ
    out["fwd_lowBQ20"] = sum(1 for r in prim if not r["is_rev"] and r["bq"] < 20)
    out["rev_lowBQ20"] = sum(1 for r in prim if r["is_rev"] and r["bq"] < 20)
    # quality falloff around variant position in ALT reads: BQ at qpos vs mean of read
    out["alt_per_read"] = []
    for r in alt_r:
        seq, quals = r["seq"], r["quals"]
        # context around variant call within the read (5 bp each side, BQs)
        lo = max(0, r["qpos"] - 5); hi = min(len(seq), r["qpos"] + 6)
        ctx = seq[lo:hi]
        ctxq = [int(q) for q in quals[lo:hi]]
        # local mismatch spectrum vs consensus in +/-WIN
        mism = []
        other_ct = 0  # C>T or G>A conversions (damage-typical)
        nm_like = 0
        for qp, rp in zip(range(len(seq)), range(r["ref_start"], r["ref_start"] + len(seq))):
            cb = cons.get(rp)
            if cb is None:
                continue
            cbase = cb[0]
            if seq[qp] != cbase:
                nm_like += 1
                mism.append(dict(rp=rp, base=seq[qp], ref=cbase, bq=int(quals[qp]), qp=qp))
                pair = (seq[qp], cbase) if not r["is_rev"] else (seq[qp], cbase)
                if (seq[qp], cbase) in (("C", "T"), ("C", "G") ) or (seq[qp] == "T" and cbase == "C") or (seq[qp] == "A" and cbase == "G"):
                    pass
                # strand-aware damage pairs: read base C vs consensus T is damage on the read's own strand context
                if (seq[qp] == "C" and cbase == "T") or (seq[qp] == "T" and cbase == "C"):
                    other_ct += 1
        out["alt_per_read"].append(dict(
            qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
            qpos=r["qpos"], qlen=r["qlen"], end_dist=r["end_dist"], pos_frac=r["pos_frac"] if "pos_frac" in r else None,
            avg_read_bq=r["avg_read_bq"], nm=r.get("nm"), context=ctx, ctx_bq=ctxq,
            n_mism=nm_like, n_ct_pairs=other_ct, mism_detail=mism,
            ref_start=r["ref_start"], mate_start=r["mate_start"], mate_rev=r["mate_rev"],
            cig=r["cig"]))
    # ref-read comparison: mean per-read mismatch burden vs consensus
    ref_mis = []
    for r in ref_r:
        seq, quals = r["seq"], r["quals"]
        nm_like = 0
        for qp, rp in zip(range(len(seq)), range(r["ref_start"], r["ref_start"] + len(seq))):
            cb = cons.get(rp)
            if cb is None:
                continue
            if seq[qp] != cb[0]:
                nm_like += 1
        ref_mis.append(nm_like)
    out["ref_reads_mismatch_mean"] = round(float(st.mean(ref_mis)), 2) if ref_mis else None
    out["ref_reads_mismatch_stdev"] = round(float(st.stdev(ref_mis)), 2) if len(ref_mis) > 1 else None
    # ref reads with low BQ at the site
    out["ref_lowBQ_reads"] = [dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                                   bq=r["bq"], end_dist=r["end_dist"]) for r in ref_r if r["bq"] < 25]
    # overlapping-mate check among alt reads: same qname twice / alt on both mates
    names = Counter(r["qname"] for r in alt_r)
    out["alt_qname_multiplicity"] = {k: v for k, v in names.items() if v > 1}
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    res = dict(tumor=analyze(bt, "tumor"), normal=analyze(bn, "normal"))
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=2)
    # concise print
    for lbl in ("tumor", "normal"):
        d = res[lbl]
        print(f"== {lbl}: prim={d['n_prim']} ref={d['n_ref_reads']} alt={d['n_alt_reads']}")
        print("   site BQ histogram:", d["bq_distribution_site"])
        print(f"   fwd_lowBQ20={d['fwd_lowBQ20']} rev_lowBQ20={d['rev_lowBQ20']}")
        print(f"   ref mismatch/consensus mean={d['ref_reads_mismatch_mean']} sd={d['ref_reads_mismatch_stdev']}")
        print(f"   alt qname multiplicity>1: {d['alt_qname_multiplicity']}")
        for row in d["alt_per_read"]:
            print(f"   ALT {row['qname']} {row['strand']} bq={row['bq']} qpos={row['qpos']}/{row['qlen']} "
                  f"end_dist={row['end_dist']} avgq={row['avg_read_bq']} ctx={row['context']} "
                  f"ctx_bq={row['ctx_bq']} n_mism={row['n_mism']} n_ct={row['n_ct_pairs']} mate={row['mate_start']}")
    print("low-BQ ref reads (tumor):", res["tumor"]["ref_lowBQ_reads"])


if __name__ == "__main__":
    main()