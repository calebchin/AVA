#!/usr/bin/env python
"""Supplementary read-level checks for VAR0067 chr20:18276466 G>C.
Custom views beyond the shared extractor (written by adjudicator, in own dir):
  A. which physical read end each alt read's variant base falls near (start-side vs end-side)
  B. per-read mismatch map in a +/-30bp window (is the alt the only deviation, or part of an error cluster?)
  C. window-level non-consensus base counts in tumor vs normal (local background of errors)
  D. NM distributions for ALL reads and for ref reads (is NM=1 at alt reads unusual?)
  E. fragment identity of alt reads (start, mate start, dup flag)
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr20", 18276466, "G", "C"
POS0 = POS1 - 1
WIN = 30


def softclip(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def window_analysis(bam, label):
    # collect reads overlapping the window once
    reads = []
    for a in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        reads.append(a)
    # per-position consensus (majority base) as reference proxy across both strands
    pos_bases = collections.defaultdict(collections.Counter)
    read_info = []
    for a in reads:
        qs = a.query_sequence
        ql = a.query_length or (len(qs) if qs else 0)
        refpos = a.reference_start
        qoff = 0
        mism = []
        if a.cigartuples and qs:
            for op, ln in a.cigartuples:
                if op == 0 or op == 7 or op == 8:  # M/=  /X
                    for i in range(ln):
                        rp = refpos + i
                        if rp is not None:
                            pos_bases[rp][qs[qoff + i].upper()] += 1
                    qoff += ln
                    refpos += ln
                elif op == 1:  # I
                    qoff += ln
                elif op == 4:  # S
                    qoff += ln
                elif op in (2, 3):  # D/N
                    refpos += ln
                elif op == 6:
                    pass
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        read_info.append(dict(a=a, nm=nm, mism=mism))

    # consensus per position (majority)
    consensus = {}
    for rp, c in pos_bases.items():
        consensus[rp] = c.most_common(1)[0][0]

    # per-read mismatches to consensus inside window
    per_read_mw = []
    for r in read_info:
        a = r["a"]
        qs = a.query_sequence
        mism = []
        if a.cigartuples and qs:
            rp = a.reference_start
            qoff = 0
            for op, ln in a.cigartuples:
                if op in (0, 7, 8):
                    for i in range(ln):
                        p = rp + i
                        if p is not None and POS0 - WIN <= p <= POS0 + WIN:
                            cb = consensus.get(p)
                            if cb and qs[qoff + i].upper() != cb:
                                mism.append((p, qs[qoff + i].upper(), cb,
                                             int(a.query_qualities[qoff + i]) if a.query_qualities else None))
                    qoff += ln
                    rp += ln
                elif op == 1:
                    qoff += ln
                elif op == 4:
                    qoff += ln
                elif op in (2, 3):
                    rp += ln
        per_read_mw.append(dict(name=a.query_name, start=int(a.reference_start), rev=bool(a.is_reverse),
                                mapq=int(a.mapping_quality), nm=r["nm"], softclip=softclip(a),
                                dup=bool(a.is_duplicate), mism=mism))

    # window-level non-consensus counts (tumor vs normal background)
    win_counts = {}
    for p in range(POS0 - 10, POS0 + 11):
        win_counts[p + 1] = dict(consensus=consensus.get(p),
                                 counts=dict(sorted(pos_bases.get(p, {}).items(), key=lambda kv: -kv[1])[:6]))
    return dict(label=label, total_window_reads=len(reads), consensus_site=consensus.get(POS0),
                window_counts=win_counts, per_read_mism=per_read_mw)


def site_read_detail(bam, label):
    out = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        qs = a.query_sequence
        if not qs or a.cigartuples is None:
            continue
        rp = a.reference_start
        qoff = 0
        qpos = None
        ref_at_site = None
        for op, ln in a.cigartuples:
            if op in (0, 7, 8):
                if rp <= POS0 < rp + ln:
                    qpos = qoff + (POS0 - rp)
                    ref_at_site = ("M", rp, ln)
                    break
                qoff += ln
                rp += ln
            elif op == 1:
                qoff += ln
            elif op == 4:
                qoff += ln
            elif op in (2, 3):
                rp += ln
        if qpos is None:
            continue
        qlen = a.query_length or len(qs)
        base = qs[qpos].upper()
        bq = int(a.query_qualities[qpos]) if a.query_qualities else None
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        try:
            mq_tag = int(a.get_tag("MQ"))
        except KeyError:
            mq_tag = None
        mat_start = None
        try:
            if a.is_paired and not a.mate_is_unmapped:
                mat_start = a.next_reference_start
        except Exception:
            pass
        out.append(dict(sample=label, base=base, bq=bq, mapq=int(a.mapping_quality),
                        rev=bool(a.is_reverse), qpos0=qpos, qlen=qlen,
                        dist_from_left=qpos, dist_from_right=qlen - 1 - qpos,
                        near_left=(qpos < 30), near_right=(qlen - 1 - qpos < 30),
                        nm=nm, mate_mq=mq_tag, dup=bool(a.is_duplicate),
                        read_start=int(a.reference_start), ref_end=int(a.reference_end),
                        mate_start=mat_start, softclip=softclip(a), name=a.query_name))
    return out


def nm_hist(reads):
    c = collections.Counter()
    for a in reads:
        try:
            c[int(a.get_tag("NM"))] += 1
        except KeyError:
            c["NA"] += 1
    return dict(sorted(c.items(), key=lambda kv: str(kv[0])))


res = {}
tb = bam_access.open_tumor()
nb = bam_access.open_normal()
res["tumor_site_detail"] = site_read_detail(tb, "tumor")
res["normal_site_detail"] = site_read_detail(nb, "normal")

# NM histograms over reads covering the site (primary only)
for label, bam in (("tumor", tb), ("normal", nb)):
    allr = [a for a in bam.fetch(CHROM, POS0, POS0 + 1)
            if not (a.is_unmapped or a.is_secondary or a.is_supplementary)]
    qs = []
    for a in allr:
        if a.query_sequence and a.cigartuples:
            rp = a.reference_start
            qoff = 0
            base = None
            for op, ln in a.cigartuples:
                if op in (0, 7, 8):
                    if rp <= POS0 < rp + ln:
                        base = a.query_sequence[qoff + POS0 - rp].upper()
                        break
                    qoff += ln
                    rp += ln
                elif op == 1:
                    qoff += ln
                elif op == 4:
                    qoff += ln
                elif op in (2, 3):
                    rp += ln
            qs.append((a, base))
    alt_reads = [a for a, b in qs if b == ALT]
    ref_reads = [a for a, b in qs if b == REF]
    res[f"{label}_nm_hist_all"] = nm_hist(allr)
    res[f"{label}_nm_hist_ref_reads"] = nm_hist(ref_reads)

w = window_analysis(tb, "tumor")
w_n = window_analysis(nb, "normal")
res["tumor_window"] = {k: w[k] for k in ("label", "total_window_reads", "consensus_site", "window_counts")}
res["normal_window"] = {k: w_n[k] for k in ("label", "total_window_reads", "consensus_site", "window_counts")}
res["tumor_per_read_mism_window"] = w["per_read_mism"]
res["normal_per_read_mism_window"] = w_n["per_read_mism"]

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0067/evidence_supplement.json"
with open(out_path, "w") as fh:
    json.dump(res, fh, indent=2)

# ---- console summary ----
print("== SITE-LEVEL READ DETAILS ==")
for d in res["tumor_site_detail"]:
    print("T", json.dumps(d, sort_keys=True))
print("normal alt-bearing reads:", [d for d in res["normal_site_detail"] if d["base"] == ALT])

print("\n== NM histograms (reads over site) ==")
print("tumor all:", res["tumor_nm_hist_all"])
print("tumor ref-reads:", res["tumor_nm_hist_ref_reads"])

print("\n== Tumor window +/-10bp non-consensus counts (1-based pos) ==")
for p in sorted(res["tumor_window"]["window_counts"], key=int):
    v = res["tumor_window"]["window_counts"][p]
    tot = sum(v["counts"].values()) or 1
    nc = {b: c for b, c in v["counts"].items() if b != v["consensus"]}
    if nc:
        print(p, "consensus", v["consensus"], "tot", tot, "noncons", nc)
print("== Normal window +/+/10bp non-consensus counts ==")
for p in sorted(res["normal_window"]["window_counts"], key=int):
    v = res["normal_window"]["window_counts"][p]
    tot = sum(v["counts"].values()) or 1
    nc = {b: c for b, c in v["counts"].items() if b != v["consensus"]}
    if nc:
        print(p, "consensus", v["consensus"], "tot", tot, "noncons", nc)

print("\n== Per-read mismatches in +/-30bp window (tumor): alt-bearing reads ==")
for r in res["tumor_per_read_mism_window"]:
    if any(1 for _ in ()):  # placeholder
        pass
    if r["mism"]:
        print(json.dumps(r))
tb.close(); nb.close()
print("\nwrote", out_path)