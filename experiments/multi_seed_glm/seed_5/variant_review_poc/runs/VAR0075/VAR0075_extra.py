#!/usr/bin/env python
"""Custom read-level deep-dive for VAR0075 (my own analysis copy; shared tools untouched)."""
import sys, os, json, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr7", 86834577, "C", "A"
POS0 = POS1 - 1
W = 30


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            r = dict(name=a.query_name if not a.is_reverse else a.query_name,
                     base=None, bq=None, qpos=None, readlen=None, from_left=None,
                     strand=("-" if a.is_reverse else "+"), mapq=int(a.mapping_quality),
                     start=int(a.reference_start), refend=int(a.reference_end),
                     dup=bool(a.is_duplicate), sec=bool(a.is_secondary or a.is_supplementary))
            if qpos is not None and a.query_sequence is not None:
                r["base"] = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    r["bq"] = int(a.query_qualities[qpos])
                r["qpos"] = int(qpos)
                r["readlen"] = len(a.query_sequence)
                r["from_left"] = int(qpos)
            rows.append(r)
    return rows


def read_seq_window(bam, start0, end0):
    """Fetch local reference sequence via bam references if available; else return None."""
    try:
        return bam.fetch(CHROM, start0, end0).reference_id and None
    except Exception:
        return None


def context_checks(bam):
    """Local sequence context: fetch a small window and report base at POS and neighbors."""
    out = {}
    try:
        # use get_reference_sequence-capable access via fetch of single position
        for col in bam.pileup(CHROM, POS0 - W, POS0 + W, truncate=False, stepper="samtools",
                              max_depth=1, min_base_quality=0):
            pass
    except Exception:
        pass
    return out


def window_variant_scan(bam, label):
    """Scan +/-30bp for positions with non-ref bases (neighbor variant context)."""
    res = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p == POS0:
            continue
        counts = Counter()
        bq_alt = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            counts[a.query_sequence[qpos].upper()] += 1
        n = sum(counts.values())
        if n == 0:
            continue
        top = counts.most_common(1)[0]
        if top[1] / n < 0.9 and n >= 10:
            res.append(dict(pos=p + 1, n=n, counts=dict(counts)))
    return res


def summarize(label, rows):
    prim = [r for r in rows if not r["dup"] and not r["sec"]]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    oth = [r for r in prim if r["base"] not in (REF, ALT) and r["base"] is not None]
    print(f"== {label}: prim={len(prim)} ref={len(ref)} alt={len(alt)} oth={len(oth)}")
    if oth:
        for r in oth:
            print("   OTHER read:", r)
    if alt:
        fl = [r["from_left"] for r in alt if r["from_left"] is not None]
        rl = [r["readlen"] for r in alt if r["readlen"] is not None]
        from_end_r = [r["readlen"] - 1 - r["from_left"] for r in alt if r["from_left"] is not None]
        print(f"   ALT readlen: n={len(rl)} min={min(rl)} max={max(rl)} median={st.median(rl)}")
        print(f"   ALT from_left (query offset of variant base): min={min(fl)} max={max(fl)} "
              f"median={st.median(fl)} vals={sorted(fl)}")
        print(f"   ALT from_right: min={min(from_end_r)} max={max(from_end_r)} median={st.median(from_end_r)}")
        fwd = [r for r in alt if r["strand"] == "+"]
        rev = [r for r in alt if r["strand"] == "-"]
        if fwd:
            flf = [r["from_left"] for r in fwd]
            print(f"   ALT fwd from_left: min={min(flf)} max={max(flf)} median={st.median(flf)}")
        if rev:
            flr = [r["readlen"] - 1 - r["from_left"] for r in rev]
            print(f"   ALT rev from_right: min={min(flr)} max={max(flr)} median={st.median(flr)}")
        # reference reads' offset distribution for comparison
        flref = [r["from_left"] for r in ref if r["from_left"] is not None]
        if flref:
            print(f"   REF from_left: min={min(flref)} max={max(flref)} median={st.median(flref)} "
                  f"frac<=30: {sum(1 for x in flref if x <= 30)}/{len(flref)}")
        # mate support: alt reads' fragment starts and mate positions unknown, but report start spread
        print(f"   ALT distinct starts: {len({r['start'] for r in alt})} over "
              f"{min(r['start'] for r in alt)}-{max(r['start'] for r in alt)}")
    return prim, alt, ref, oth


def main():
    out = {}
    bt = bam_access.open_tumor()
    rows_t = collect(bt)
    print("--- context scan TUMOR +/-30bp (positions with <90% consensus, n>=10):")
    for d in window_variant_scan(bt, "tumor"):
        print("   ", d)
    summarize("TUMOR", rows_t)
    bn = bam_access.open_normal()
    rows_n = collect(bn)
    summarize("NORMAL", rows_n)
    bt.close(); bn.close()


if __name__ == "__main__":
    main()