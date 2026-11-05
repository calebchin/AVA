#!/usr/bin/env python
"""Custom read-level probe for VAR0160 chr4:26774289 C>T.
Adds vs shared extractor: per-read full detail (CIGAR, read length, query pos,
mismatch positions + their BQs), background error context across a +/-10bp window.
Single pass: pileup columns are materialized inside the iterator.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 26774289, "C", "T"
POS0 = POS1 - 1
W = 10

def get_nm(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None

def probe(bam, label):
    out = {"label": label}
    cols = []  # each: dict(pos, reads=[snapshot])
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        snap = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                snap.append(dict(base=None, skip=True))
                continue
            qlen = a.query_length or len(a.query_sequence or "")
            snap.append(dict(
                base=a.query_sequence[qp].upper(),
                bq=int(a.query_qualities[qp]),
                mapq=int(a.mapping_quality), rev=a.is_reverse,
                start=int(a.reference_start), end=int(a.reference_end),
                qlen=qlen, qpos=qp, qname=a.query_name,
                nm=get_nm(a), cig=a.cigarstring, skip=False))
        cols.append(dict(pos=rp, reads=snap))

    majority = {}
    for c in cols:
        cnt = {}
        for r in c["reads"]:
            if r.get("base"):
                cnt[r["base"]] = cnt.get(r["base"], 0) + 1
        if cnt:
            majority[c["pos"]] = max(cnt, key=cnt.get)

    loc = next(c for c in cols if c["pos"] == POS0)
    rows = [r for r in loc["reads"] if not r.get("skip")]
    out["n_primary_at_locus"] = len(rows)
    counters = {}
    for r in rows:
        counters[r["base"]] = counters.get(r["base"], 0) + 1
    out["base_counts"] = counters

    # Aligned-pair mismatch scan within +/- window, per read instance.
    # Rescan the whole window with get_aligned_pairs for alt reads only (cheap).
    alt_reads = [r for r in rows if r["base"] == ALT]
    ref_reads = [r for r in rows if r["base"] == REF]

    # window-wide mismatch structure: walk pileup again collecting per-read pairs
    win_mm = []   # (relpos, base, bqs)
    ref_pair_total = 0
    ref_err = 0
    mm_by_enddist = {}
    alt_read_mm = {}  # qname -> list
    for c in cols:
        rp = c["pos"]
        exp = majority.get(rp)
        if exp is None:
            continue
        for r in c["reads"]:
            if r.get("skip") or not r.get("base"):
                continue
            d = min(r["qpos"], r["qlen"] - 1 - r["qpos"])
            if r["base"] != exp:
                rel = rp - POS0
                win_mm.append(dict(rel=rel, base=r["base"], exp=exp, bq=r["bq"],
                                   rev=r["rev"], mapq=r["mapq"], enddist=d,
                                   nm=r["nm"], start=r["start"]))
                b = min(d, 31) // 5 * 5
                mm_by_enddist[b] = mm_by_enddist.get(b, 0) + 1
                if rp == POS0:
                    alt_read_mm.setdefault((r["start"], r["qpos"]), []).append(
                        dict(rel=rel, base=r["base"], bq=r["bq"], rev=r["rev"],
                             mapq=r["mapq"], enddist=d, nm=r["nm"], cig=r["cig"],
                             qname=r["qname"], start=r["start"], qpos=r["qpos"], qlen=r["qlen"]))
    out["alt_read_mm_records"] = list(alt_read_mm.values())
    out["window_mismatch_count"] = len(win_mm)
    out["window_mismatch_by_enddist_bin"] = dict(sorted(mm_by_enddist.items()))
    # error rate by strand
    fwd_mm = sum(1 for m in win_mm if not m["rev"])
    out["window_mm_fwd"] = fwd_mm
    out["window_mm_rev"] = len(win_mm) - fwd_mm
    # mismatch BQ distribution across window
    bqs = sorted(m["bq"] for m in win_mm)
    out["window_mm_bqs"] = bqs
    # mismatches on alt reads beyond the alt base itself
    extra = []
    for recs in alt_read_mm.values():
        for m in recs:
            pass
    # count alt-base mismatches vs other mismatches within window for alt-base reads
    out["win_mm_relpos_hist"] = {}
    for m in win_mm:
        out["win_mm_relpos_hist"][m["rel"]] = out["win_mm_relpos_hist"].get(m["rel"], 0) + 1
    # expected-error check: ref-read BQ distribution at locus for context
    out["ref_bq_at_locus"] = sorted(r["bq"] for r in ref_reads)
    out["baseq_hist_window"] = None
    return out

def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    rep = {"variant_id": "VAR0160_probe"}
    rep["tumor"] = probe(bt, "tumor"); bt.close()
    rep["normal"] = probe(bn, "normal"); bn.close()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_out.json")
    with open(out_path, "w") as fh:
        json.dump(rep, fh, indent=2)
    t, n = rep["tumor"], rep["normal"]
    print("TUMOR base counts:", t["base_counts"])
    for recs in t["alt_read_mm_records"]:
        m = recs[0]
        print("  ALT read %s start=%d qpos=%d/%d enddist=%d bq=%d mapq=%d rev=%s nm=%s cig=%s" %
              (m["qname"], m["start"], m["qpos"], m["qlen"], m["enddist"], m["bq"],
               m["mapq"], m["rev"], m["nm"], m["cig"]))
    print("  window mismatch count:", t["window_mismatch_count"],
          "by enddist bin:", t["window_mismatch_by_enddist_bin"],
          "fwd/rev:", t["window_mm_fwd"], t["window_mm_rev"])
    print("  window mm relpos hist:", t["win_mm_relpos_hist"])
    print("  window mm BQs:", t["window_mm_bqs"])
    print("  ref BQs at locus (min5):", t["ref_bq_at_locus"][:5], "...", t["ref_bq_at_locus"][-5:])
    print("NORMAL base counts:", n["base_counts"])
    for recs in n["alt_read_mm_records"][:5]:
        m = recs[0]
        print("  ALT read", m["qname"], "bq", m["bq"], "mapq", m["mapq"], "enddist", m["enddist"])
    print("  NORMAL window mismatches:", n["window_mismatch_count"],
          n["window_mismatch_by_enddist_bin"], "relpos:", n["win_mm_relpos_hist"])
    print("full:", out_path)

main()