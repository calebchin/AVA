#!/usr/bin/env python
"""Custom extractor copy for VAR0045 (chr7:95038129 T>A).

Based on shared scripts/extract_pileup_features.py; ADDITIONS only:
  * full per-read table w/ QNAME hash, read length, read1/read2, mate start
  * distinct QNAME (molecule) count among alt reads (overlap-collapsed)
  * ref-read NM/mismatch baseline next to alt-read NM
  * neighboring-mismatch burden per alt vs ref read (window +-10bp)
  * every non-ref base at the site in tumor AND normal, with BQ
"""
import argparse, json, os, sys, statistics as st, binascii
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

ch, pos1, ref, alt = "chr7", 95038129, "T", "A"
pos0 = pos1 - 1

def fetch_sample(bam, label):
    rows = []
    for col in bam.pileup(ch, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(qname=hashlib_md5(aln.query_name), base=None, bq=None, mapq=int(aln.mapping_quality),
                     rev=bool(aln.is_reverse), r1=bool(aln.is_read1), r2=bool(aln.is_read2),
                     qlen=aln.query_length, ref_start=int(aln.reference_start),
                     mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                     dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                     qcfail=bool(aln.is_qcfail), nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
            rows.append(r)
    return rows

def hashlib_md5(s):
    import hashlib
    return hashlib.md5(s.encode()).hexdigest()[:10]

def nm_over_window(aln, pos0, win=10):
    """count mismatches vs ref in [pos0-win, pos0+win] for an aligned read"""
    from itertools import groupby
    a = aln
    if a.cigartuples is None:
        return None
    rpos = a.reference_start
    qpos = 0
    mm = 0
    seq = a.query_sequence
    quals = a.query_qualities
    refseq = a.get_reference_sequence()
    # use get_aligned_pairs with matches
    for qr, rr in a.get_aligned_pairs(matches_only=True):
        if not (pos0 - win <= rr <= pos0 + win):
            continue
        if seq[qr].upper() != refseq[rr - a.reference_start].upper():
            mm += 1
    return mm

def main():
    bt = bam_access.open_tumor()
    trows = fetch_sample(bt, "tumor")
    # need AlignFile objects for NM window; refetch reads objects
    taln_at_site = []
    for col in bt.pileup(ch, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == pos0:
            taln_at_site = [pr.alignment for pr in col.pileups]
    bt.close()
    bn = bam_access.open_normal()
    nrows = fetch_sample(bn, "normal")
    naln_at_site = []
    for col in bn.pileup(ch, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == pos0:
            naln_at_site = [pr.alignment for pr in col.pileups]
    bn.close()

    out = dict(variant_id="VAR0045", locus=f"{ch}:{pos1}", custom_additions=True)

    def q(r):  # primary only
        return not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])

    T_alt = [r for r in trows if q(r) and r["base"] == alt]
    T_ref = [r for r in trows if q(r) and r["base"] == ref]
    T_oth = [r for r in trows if q(r) and r["base"] not in (ref, alt)]
    N_alt = [r for r in nrows if q(r) and r["base"] == alt]
    N_ref = [r for r in nrows if q(r) and r["base"] == ref]
    N_oth = [r for r in nrows if q(r) and r["base"] not in (ref, alt)]

    # alt read detail table
    taln_by_hash = {hashlib_md5(a.query_name): a for a in taln_at_site}
    alt_detail = []
    for r in T_alt:
        a = taln_by_hash.get(r["qname"])
        d = dict(r)
        d["nm_win10"] = nm_over_window(a, pos0) if a else None
        d["cigar"] = [(op, ln) for op, ln in a.cigartuples] if a.cigartuples else None
        d["is_reverse"] = a.is_reverse
        alt_detail.append(d)

    ref_nm = [r["nm"] for r in T_ref if r["nm"] is not None]
    alt_nm = [r["nm"] for r in T_alt if r["nm"] is not None]
    ref_nm_win, alt_nm_win = [], []
    for a in taln_at_site:
        h = hashlib_md5(a.query_name)
        base = next((r["base"] for r in trows if r["qname"] == h), None)
        if not q({"dup": a.is_duplicate, "sec": a.is_secondary, "supp": a.is_supplementary, "qcfail": a.is_qcfail}):
            continue
        w = nm_over_window(a, pos0)
        if base == ref and w is not None:
            ref_nm_win.append(w)
        elif base == alt and w is not None:
            alt_nm_win.append(w)

    def agg(v):
        v = [x for x in v if x is not None]
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=float(st.median(v)),
                    min=float(min(v)), max=float(max(v))) if v else dict(n=0, mean=None, median=None, min=None, max=None)

    # molecule-level collapse: alt reads sharing QNAME = same fragment seen twice
    alt_qnames = [r["qname"] for r in T_alt]
    frag_pair_qnames = sorted({x for x in alt_qnames if alt_qnames.count(x) > 1})
    start_counts = {}
    for r in T_alt:
        start_counts[r["ref_start"]] = start_counts.get(r["ref_start"], 0) + 1

    out["tumor_alt_detail"] = alt_detail
    out["tumor_alt_qname_counts"] = {q: alt_qnames.count(q) for q in set(alt_qnames)}
    out["tumor_alt_same_start_table"] = start_counts
    out["nm_ref_reads"] = agg(ref_nm)
    out["nm_alt_reads"] = agg(alt_nm)
    out["nm_window10_ref_reads"] = agg(ref_nm_win)
    out["nm_window10_alt_reads"] = agg(alt_nm_win)
    out["tumor_nonref_all_reads"] = [dict(qname=r["qname"], base=r["base"], bq=r["bq"], mapq=r["mapq"],
                                          rev=r["rev"], start=r["ref_start"], dup=r["dup"], sec=r["sec"], supp=r["supp"]) for r in T_oth]
    out["normal_nonref_all_reads"] = [dict(qname=r["qname"], base=r["base"], bq=r["bq"], mapq=r["mapq"],
                                           rev=r["rev"], start=r["ref_start"], dup=r["dup"], sec=r["sec"], supp=r["supp"]) for r in N_oth]
    out["tumor_ref_read1_read2"] = dict(r1=sum(1 for r in T_ref if r["r1"]), r2=sum(1 for r in T_ref if r["r2"]))
    out["tumor_alt_read1_read2"] = dict(r1=sum(1 for r in T_alt if r["r1"]), r2=sum(1 for r in T_alt if r["r2"]))
    out["tumor_alt_mate_starts"] = [r["mate_start"] for r in T_alt]
    out["tumor_qlen_alt"] = agg([r["qlen"] for r in T_alt])
    out["nm_ref_reads"] = agg(ref_nm)
    out["normal_ref_fwd_rev"] = dict(fwd=sum(1 for r in N_ref if not r["rev"]), rev=sum(1 for r in N_ref if r["rev"]))
    # normal non-ref base count / read detail BQ distribution
    out["normal_lowBQ_ref_reads"] = [dict(qname=r["qname"], bq=r["bq"], base=r["base"], start=r["ref_start"], rev=r["rev"]) for r in N_ref if (r["bq"] or 0) < 20]
    out["tumor_ref_read_starts"] = sorted(set(r["ref_start"] for r in T_ref))

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0045/custom_view.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({k: out[k] for k in ("tumor_alt_qname_counts", "tumor_alt_same_start_table",
        "nm_ref_reads", "nm_alt_reads", "nm_window10_ref_reads", "nm_window10_alt_reads",
        "tumor_alt_read1_read2", "tumor_alt_mate_starts", "tumor_qlen_alt",
        "normal_ref_fwd_rev", "tumor_ref_read1_read2")}, indent=2, default=str))
    print("--- alt detail ---")
    print(json.dumps(alt_detail, indent=2, default=str))
    print("--- normal non-ref ---")
    print(json.dumps(out["normal_nonref_all_reads"], indent=2, default=str))
    print("--- tumor non-ref ---")
    print(json.dumps(out["tumor_nonref_all_reads"], indent=2, default=str))
    print("n tumor ref distinct starts:", len(out["tumor_ref_read_starts"]))

if __name__ == "__main__":
    main()
