#!/usr/bin/env python
"""Quantitative follow-ups for VAR0074 (blind, read-level):
 1. exact dist-from-start distribution of FORWARD ref reads vs alt reads at the
    site (permutation p-value + Mann-Whitney U), plus the same for dist-from-end
 2. for tumor alt reads: positions/BQ of the extra mismatches (NM-1) inside the
    read -- are they clustered near the read start / near the variant?
"""
import os, sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr1", 13378066
POS0 = POS1 - 1


def qpos(aln, refpos0):
    if aln.query_sequence is None:
        return None
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == refpos0:
            return qp
    return None


def collect():
    out = {}
    bt = bam_access.open_tumor()
    reads = []
    for aln in bt.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        qp = qpos(aln, POS0)
        if qp is None or aln.query_length is None:
            continue
        base = aln.query_sequence[qp].upper()
        bq = aln.query_qualities[qp] if aln.query_qualities else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        # extra-mismatch layout inside the read (walk the CIGAR once)
        extras_bq = []
        if nm:
            seq = aln.query_sequence
            refseq = aln.get_reference_sequence()  # ref seq of the aligned span
            if seq is not None and refseq is not None:
                bqlist = aln.query_qualities
                qs, ri = 0, 0  # query and ref-span offsets
                rs = aln.reference_start
                for op, ln in (aln.cigartuples or []):
                    if op in (0, 7, 8):  # M/=/X -- consume both
                        # NOTE: get_reference_sequence is indexed by ref-span offset
                        for k in range(ln):
                            rp = rs + ri + k
                            if rp != POS0 and seq[qs + k] != refseq[ri + k]:
                                tbq = int(bqlist[qs + k]) if bqlist is not None else None
                                extras_bq.append(dict(pos=rp + 1, qpos=qs + k,
                                                      read_base=seq[qs + k].upper(),
                                                      ref_base=refseq[ri + k].upper(),
                                                      bq=tbq, qpos0=qs + k))
                        qi_var = qs
                        qs += ln; ri += ln
                    elif op == 1:
                        qs += ln
                    elif op == 2:
                        ri += ln
                    elif op == 4:
                        qs += ln
                    elif op == 5:
                        pass
            for e in extras_bq:
                e["dist_left"] = e["qpos"]
                e["dist_right"] = aln.query_length - 1 - e["qpos"] if e["qpos"] is not None and aln.query_length else None
                e["rel_to_site"] = e["qpos"] - (qpos(aln, POS0) or 0)
        reads.append(dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                          base=base, bq=int(bq) if bq is not None else None,
                          mapq=aln.mapping_quality, qlen=aln.query_length,
                          qpos=qp, nm=nm, start=int(aln.reference_start),
                          extras=extras_bq))
    bt.close()
    out["tumor_site_reads"] = reads
    return out


def mannwhitney_u(x, y):
    u = sum(1 for a in x for b in y if a > b) + 0.5 * sum(1 for a in x for b in y if a == b)
    return u


def perm_p(x, y, obs_stat, nperm=20000, tail="low"):
    import random
    random.seed(0)
    pool = x + y
    cnt = 0
    n = len(x)
    for _ in range(nperm):
        random.shuffle(pool)
        xs = pool[:n]
        ys = pool[n:]
        if tail == "low":
            st = min(mannwhitney_u(xs, ys) / (len(xs) * max(1, len(ys))),
                     mannwhitney_u(ys, xs) / (len(ys) * max(1, len(xs))))
        else:
            st = mannwhitney_u(xs, ys) / (len(xs) * max(1, len(ys)))
        if abs(st - obs_stat) <= 1e-9 or (tail == "low" and st <= obs_stat):
            cnt += 1
    return (cnt + 1) / (nperm + 1)


def main():
    res = collect()
    reads = res["tumor_site_reads"]
    fw_ref = [r["qpos"] for r in reads if r["base"] == "C" and r["strand"] == "+"]
    fw_alt = [r["qpos"] for r in reads if r["base"] == "T" and r["strand"] == "+"]
    dr_ref = [r["qlen"] - 1 - r["qpos"] for r in reads if r["base"] == "C"]
    dr_alt = [r["qlen"] - 1 - r["qpos"] for r in reads if r["base"] == "T"]
    print("fwd ref n=%d qpos sorted=%s" % (len(fw_ref), sorted(fw_ref)))
    print("fwd alt n=%d qpos sorted=%s" % (len(fw_alt), sorted(fw_alt)))
    if fw_alt and fw_ref:
        m = len(fw_alt)
        obs = sum(1 for a in fw_alt if a <= max(43, 0))
        emp = sorted(fw_ref)
        # exact: how many ref fwd reads have qpos <= 43
        thr = max(fw_alt)
        le = sum(1 for v in fw_ref if v <= thr) / len(fw_ref)
        print(f"P(ref fwd qpos <= {thr}) = {le:.3f}; P(all {m} alt <= {thr}) if iid from ref dist = {le**m:.2e}")
        u_stat = mannwhitney_u(fw_alt, fw_ref) / (len(fw_alt) * len(fw_ref))
        u_stat_r = mannwhitney_u(fw_ref, fw_alt) / (len(fw_alt) * len(fw_ref))
        print(f"Mann-Whitney: U(alt<ref)={u_stat:.3f}, U(ref<alt)={u_stat_r:.3f}, p1(perm)~{perm_p(list(fw_alt), list(fw_ref), 0, tail='low'):.4f}")
    print("dist_right ref=%s" % sorted(dr_ref))
    print("dist_right alt=%s" % sorted(dr_alt))
    print()
    print("ALT READS detail:")
    for r in reads:
        if r["base"] == "T":
            print(" ", json.dumps(r))
    ref_nms = Counter(r["nm"] for r in reads if r["base"] == "C")
    alt_nms = Counter(r["nm"] for r in reads if r["base"] == "T")
    print("ref NM:", dict(ref_nms), " alt NM:", dict(alt_nms))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_extras.json"), "w") as fh:
        json.dump(res, fh, indent=2)


if __name__ == "__main__":
    main()