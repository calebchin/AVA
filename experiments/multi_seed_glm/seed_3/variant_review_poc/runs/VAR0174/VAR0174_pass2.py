#!/usr/bin/env python
"""Second-pass custom analysis: indel-safe mismatch spectrum via get_aligned_pairs,
C<->T (damage-like) conversion rates, and window consensus minority info for VAR0174."""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
from collections import Counter

CHROM, POS1, REF, ALT = "chr8", 95423640, "C", "T"
POS0 = POS1 - 1
WIN = 25
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0174_pass2.json")


def consensus(bam, lo, hi):
    per_col = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=20, ignore_overlaps=False):
        rp = col.reference_pos
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            c[aln.query_sequence[qpos].upper()] += 1
        per_col[rp] = c.most_common(1)[0] if c else (None, 0)
    return per_col


def mismatches(bam, label):
    lo, hi = POS0 - WIN, POS0 + WIN
    cons = consensus(bam, lo, hi)
    per_read = []
    all_conversions = Counter()
    depths = {rp: n for rp, (b, n) in cons.items()}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            seq = aln.query_sequence.upper()
            quals = aln.query_qualities
            rec = dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                       bq=int(quals[qpos]) if quals is not None else None, base=seq[qpos])
            mm = []
            for (qp, rp) in aln.get_aligned_pairs():
                if qp is None or rp is None or not (lo <= rp <= hi):
                    continue
                cb = cons.get(rp, (None, 0))[0]
                if cb is None:
                    continue
                rb = seq[qp]
                if rb != cb:
                    bq_v = int(quals[qp]) if quals is not None else None
                    mm.append(dict(rp=rp, read=rb, ref=cb, bq=bq_v))
                    key = f"{rb}>{cb}"
                    if {rb, cb} <= {"C", "T"}:
                        all_conversions[f"read_{key}"] += 1
            rec["n_mism"] = len(mm)
            rec["mism"] = mm
            per_read.append(rec)
    reads_with_base = [r for r in per_read if r["base"] in (REF, ALT)]
    out = dict(label=label, window=[lo + 1, hi + 1],
               n_reads=len(reads_with_base),
               alt_reads=[r for r in reads_with_base if r["base"] == ALT],
               ref_reads=[r for r in reads_with_base if r["base"] == REF],
               conversions=all_conversions)
    rm = [r["n_mism"] for r in out["ref_reads"]]
    out["ref_mism_mean"] = round(float(st.mean(rm)), 2)
    out["ref_mism_median"] = st.median(rm)
    out["ref_mism_max"] = max(rm)
    out["ref_mism_hist"] = dict(Counter(rm))
    return out, cons


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t, tc = mismatches(bt, "tumor"); bt.close()
    n, nc = mismatches(bn, "normal"); bn.close()
    res = dict(tumor=t, normal=n, tumor_consensus={str(k + 1): v for k, v in tc.items()},
               normal_consensus={str(k + 1): v for k, v in nc.items()})
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=2)
    for lbl, d in (("TUMOR", t), ("NORMAL", n)):
        print(f"== {lbl}: ref reads mismatch-vs-consensus mean={d['ref_mism_mean']} "
              f"median={d['ref_mism_median']} max={d['ref_mism_max']} hist={d['ref_mism_hist']}")
        print(f"   conversion counts (read>consensus, C/T-only pairs): {dict(d['conversions'])}")
        for r in d["alt_reads"]:
            mm = [(m["rp"], m["read"], m["ref"], m["bq"]) for m in r["mism"]]
            print(f"   ALT {r['qname']} {r['strand']} bq={r['bq']} n_mism={r['n_mism']} details={mm}")
    # reference context around the site from consensus
    ctx = "".join(tc.get(rp, ("-", 0))[0] for rp in range(POS0 - WIN, POS0 + WIN + 1))
    print("TUMOR consensus ±25bp context:", ctx)


if __name__ == "__main__":
    main()