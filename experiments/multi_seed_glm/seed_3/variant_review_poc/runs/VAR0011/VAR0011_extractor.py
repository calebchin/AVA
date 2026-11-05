#!/usr/bin/env python
"""VAR0011 custom derivative of extract_pileup_features.py (copied into this agent's
workdir; shared script untouched).

Changes vs the shared script:
  * also profiles REF reads (NM distribution, mismatch positions) for a baseline
  * for ALT reads: exact query positions of every mismatch vs the reference, so we can
    tell whether the extra non-variant mismatches cluster at a shared genomic position
    (systematic misalignment signature) or are scattered (random error)
  * qname / mate coords / mate strand for alt reads, to resolve the two same-start reads
  * neighboring-window scan +-50bp: indel events and per-position alt-base counts in the
    pileup, plus the reference sequence context (via the BAM header reference length only,
    no external files)
"""
import json, os, statistics as st, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 136370294, "C", "T"
POS0 = POS1 - 1
FLANK = 50


def mismatch_positions(aln, pos0, ref_base, alt_base):
    """Genomic positions (0-based) where the read's base disagrees with ref, ignoring
    N and marking the variant site itself."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out, None
    for rpos, qpos in pairs:
        if rpos is None or qpos is None:
            continue
        if not (POS0 - FLANK <= rpos <= POS0 + FLANK):
            continue
        b = aln.query_sequence[qpos].upper()
        # reference base at this position is C only at the variant site; for other
        # positions we infer ref identity from the pileup consensus below instead.
        out.append((rpos, b, int(aln.query_qualities[qpos]) if aln.query_qualities else None))
    return out


def profile(bam, tag):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        reads = list(col.pileups)
    prim = []
    for pr in reads:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None:
            continue
        prim.append((pr, aln))

    # ---- mismatch scan across a +-50bp window for every primary read at the site
    win_err = {}   # rpos -> list of (base, bq) observed across all reads
    for pr, aln in prim:
        for rpos, b, bq in mismatch_positions(aln, POS0, REF, ALT):
            win_err.setdefault(rpos, []).append((b, bq))
    # indel census in window
    indels = {}
    seen = set()
    for pr, aln in prim:
        for op, ln in (aln.cigartuples or []):
            if op in (1, 2):
                # accumulate per read start + op + len
                key = (op, ln)
                indels[key] = indels.get(key, 0) + 1

    n_alt = sum(1 for pr, aln in prim if aln.query_sequence[pr.query_position].upper() == ALT)
    n_ref = sum(1 for pr, aln in prim if aln.query_sequence[pr.query_position].upper() == REF)
    other = len(prim) - n_alt - n_ref

    # per-read detail
    alt_detail, ref_nm = [], []
    for pr, aln in prim:
        qpos = pr.query_position
        b = aln.query_sequence[qpos].upper()
        qlen = aln.query_length or len(aln.query_sequence)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        entry = dict(qname=aln.query_name, base=b, strand=("-" if aln.is_reverse else "+"),
                     read1=aln.is_read1, read2=aln.is_read2,
                     ref_start=int(aln.reference_start),
                     end_dist=min(qpos, qlen - 1 - qpos),
                     bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                     mapq=int(aln.mapping_quality), nm=nm)
        if b == ALT:
            entry["mismatches_in_window"] = [
                dict(rpos=r + 1, base=bb, bq=bqq) for r, bb, bqq in mismatch_positions(aln, POS0, REF, ALT)
            ]
            entry["mate_start"] = (aln.next_reference_start if aln.next_reference_start is not None else None)
            try:
                m = int(aln.get_tag("MQ")) if aln.has_tag("MQ") else None
            except KeyError:
                m = None
            entry["mate_mapq_tag"] = m
            entry["insert_size"] = aln.template_length
            alt_detail.append(entry)
        else:
            ref_nm.append((b, nm))

    ref_nm_vals = [nm for _, nm in ref_nm if nm is not None]
    ref_nm_hist = {}
    for v in ref_nm_vals:
        ref_nm_hist[v] = ref_nm_hist.get(v, 0) + 1

    # consensus of window positions (exclude reads that themselves carry a mismatched base)
    win_cons = {}
    for rpos in sorted(win_err):
        obs = win_err[rpos]
        if len(obs) <= 1:
            continue
        alt_here = [o for o in obs if o[0] != REF and rpos == POS0]
        # count non-consensus bases at each window position
        from collections import Counter
        c = Counter(o[0] for o in obs)
        top, tc = c.most_common(1)[0]
        noncons = len(obs) - tc
        win_cons[rpos + 1] = dict(n=len(obs), top_base=top,
                                  nonconsensus_count=noncons,
                                  nonconsensus=len(obs) - tc)
    return dict(tag=tag, primary=len(prim), ref=n_ref, alt=n_alt, other=other,
                ref_nm_histogram=ref_nm_hist, ref_nm_mean=round(st.mean(ref_nm_vals), 3) if ref_nm_vals else None,
                alt_read_detail=alt_detail,
                window_indel_census={f"op{op}_len{ln}": c for (op, ln), c in sorted(indels.items())},
                window_nonconsensus_by_pos={p: d for p, d in win_cons.items() if d["nonconsensus_count"] > 0})


def main():
    bt = bam_access.open_tumor()
    t = profile(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    n = profile(bn, "normal")
    bn.close()
    out = dict(variant_id="VAR0011", custom_features={t["tag"]: t, n["tag"]: n})
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json"), "w") as fh:
        json.dump(out, fh, indent=2)

    for s in (t, n):
        print(f"== {s['tag']}: primary={s['primary']} ref={s['ref']} alt={s['alt']} other={s['other']}")
        print(f"   ref NM histogram: {s['ref_nm_histogram']} (mean {s['ref_nm_mean']})")
        print(f"   window indels: {s['window_indel_census']}")
        w = s["window_nonconsensus_by_pos"]
        print(f"   window non-consensus positions ({len(w)}): "
              + ", ".join(f"{p}:{d['nonconsensus_count']}/{d['n']}!= {d['top_base']}" for p, d in sorted(w.items())))
        if s["tag"] == "tumor":
            for d in s["alt_read_detail"]:
                mm = d["mismatches_in_window"]
                extra = [f"{m['rpos']}:{m['base']}@Q{m['bq']}" for m in mm if m["rpos"] != POS1]
                print(f"   ALT {d['qname']} {d['strand']}{'1' if d['read1'] else '2'} st={d['ref_start']} "
                      f"end={d['end_dist']} BQ={d['bq']} NM={d['nm']} insize={d['insert_size']} "
                      f"mate={d['mate_start']} extraMM={extra}")


if __name__ == "__main__":
    main()