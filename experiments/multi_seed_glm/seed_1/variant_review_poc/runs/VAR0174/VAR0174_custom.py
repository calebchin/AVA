#!/usr/bin/env python
"""Custom derived features for VAR0174 chr8:95423640 C>T.
Modifies/extends the shared extractor: adds per-read cycle position, read-mean BQ,
window mismatch cloud (vs local modal base, no reference fasta needed), and mate/fragment
detail. Writes derived features into the evidence.json produced by the shared extractor.
Run from this directory (bam_access.py copy lives here).
"""
import json, os, sys, statistics as st
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr8", 95423640, "C", "T"
POS0 = POS1 - 1
WIN = 15
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def window_stats(bam):
    """Fetch reads spanning the site; per-read collect base/BQ at site, cycle pos,
    read-mean BQ, and mismatches vs window modal base (variant site excluded)."""
    col_by_pos = {}
    reads = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        refpos = col.reference_pos
        if not (POS0 - WIN <= refpos <= POS0 + WIN):
            continue
        if not (2 <= len(col.pileups) * 2 <= 400):  # cheap sanity; keep going anyway
            pass
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            bases.append((aln.query_name, qpos is not None, base))
        # modal base among present bases
        present = [b for _, ok, b in bases if ok and b is not None]
        modal = st.mode(present) if present else None
        col_by_pos[refpos] = dict(modal=modal, per_read={qn: (b if ok and b is not None else None)
                                                        for qn, ok, b in bases})
    return col_by_pos


def site_read_rows(bam):
    rows = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            seq = aln.query_sequence
            quals = aln.query_qualities
            mean_bq = (round(sum(quals) / len(quals), 1) if quals and len(quals) else None)
            first50_mean = (round(sum(quals[:50]) / min(50, len(quals)), 1) if quals else None)
            rows.setdefault(aln.query_name, dict(
                qname=aln.query_name, base=seq[qpos].upper(),
                bq=int(quals[qpos]) if quals is not None else None,
                mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                qlen=qlen, qpos=qpos,
                frac_pos=round(qpos / max(qlen - 1, 1), 3),
                end_dist=min(qpos, qlen - 1 - qpos),
                mean_bq=mean_bq, first50_mean_bq=first50_mean,
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                softclip=softclip_len(aln), ref_start=int(aln.reference_start),
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                supp=bool(aln.is_supplementary), mate_start=None,
                mate_rev=None, pair_proper=bool(aln.is_proper_pair)))
    for r in rows.values():
        pass
    return rows


def collect(bam):
    rows = site_read_rows(bam)
    # second pass for mate coords
    fetched = {}
    for r in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        fetched[r.query_name] = r
    for name, r in rows.items():
        a = fetched.get(name)
        if a is not None and a.is_paired and not a.mate_is_unmapped:
            r["mate_start"] = int(a.next_reference_start)
            r["mate_rev"] = bool(a.mate_is_reverse)
    # window mismatch cloud
    col_by_pos = window_stats(bam)
    for r in rows.values():
        mm, mm_detail, alt_pos_bases = 0, [], []
        for off in range(-WIN, WIN + 1):
            pos = POS0 + off
            info = col_by_pos.get(pos)
            if info is None or info["modal"] is None:
                continue
            b = info["per_read"].get(r["qname"])
            if b is None:
                continue
            if off == 0:
                continue
            if b != info["modal"]:
                if -5 <= off <= 5:
                    mm_detail.append(f"{pos-POS0:+d}{b}")
                mm += 1
        r["win_mismatches_modalfiltered"] = mm
        r["win_mm_detail_5bp"] = ",".join(mm_detail)
    prim = [r for r in rows.values() if not (r["sec"] or r["supp"] or r["dup"])]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    def agg(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return dict(n=0)
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=float(st.median(vals)),
                    min=min(vals), max=max(vals))
    out = dict(
        site_primary_depth=len(prim), n_ref=len(ref), n_alt=len(alt), n_oth=len(oth),
        alt_frac_pos=agg([r["frac_pos"] for r in alt]),
        ref_frac_pos=agg([r["frac_pos"] for r in ref]),
        alt_mean_bq_of_read=agg([r["mean_bq"] for r in alt]),
        ref_mean_bq_of_read=agg([r["mean_bq"] for r in ref]),
        alt_first50_bq=agg([r["first50_mean_bq"] for r in alt]),
        ref_first50_bq=agg([r["first50_mean_bq"] for r in ref]),
        ref_nm=agg([r["nm"] for r in ref]),
        alt_nm=agg([r["nm"] for r in alt]),
        alt_win_mm=agg([r["win_mismatches_modalfiltered"] for r in alt]),
        ref_win_mm=agg([r["win_mismatches_modalfiltered"] for r in ref]),
        alt_win_mm_mean=agg([r["win_mismatches_modalfiltered"] for r in alt]),
        ref_read_qlens=agg([r["qlen"] for r in ref]),
        alt_read_qlens=agg([r["qlen"] for r in alt]),
        alt_fragments=len({(r["ref_start"], r["mate_start"]) for r in alt}),
        alt_qlen_distinct=[r["qlen"] for r in alt],
        oth_bases=[(r["base"], r["bq"], r["mapq"]) for r in oth],
        alt_reads=[{k: r[k] for k in ("qname", "base", "bq", "mapq", "is_rev", "qlen", "qpos",
                                      "frac_pos", "end_dist", "mean_bq", "first50_mean_bq", "nm",
                                      "softclip", "ref_start", "mate_start", "mate_rev",
                                      "win_mismatches_modalfiltered", "win_mm_detail_5bp")}
                   for r in alt],
        ref_nm_hist={},
        ref_bq_at_site_hist={},
        bq11_ref_reads_frac=round(sum(1 for r in ref if r["bq"] is not None and r["bq"] < 20) / len(ref), 3) if ref else None,
    )
    for r in ref:
        key = r["nm"]
        out["ref_nm_hist"][str(key)] = out["ref_nm_hist"].get(str(key), 0) + 1
        bq = r["bq"]
        out["ref_bq_at_site_hist"][str(bq)] = out["ref_bq_at_site_hist"].get(str(bq), 0) + 1
    # position in read of all ref reads with bq<20 to compare cycle distribution
    return out


def main():
    bt = bam_access.open_tumor()
    tn = collect(bt)
    bt.close()
    bn = bam_access.open_normal()
    nn = collect(bn)
    bn.close()

    with open(os.path.join(HERE, "evidence.json")) as fh:
        ev = json.load(fh)
    ev["derived"] = dict(window_bp=WIN, tumor=tn, normal=nn)
    with open(os.path.join(HERE, "evidence.json"), "w") as fh:
        json.dump(ev, fh, indent=2)

    print("TUMOR alt frac_pos:", tn["alt_frac_pos"], " ref frac_pos:", tn["ref_frac_pos"])
    print("TUMOR alt mean-BQ-of-read:", tn["alt_mean_bq_of_read"], " ref:", tn["ref_mean_bq_of_read"])
    print("TUMOR alt first50BQ:", tn["alt_first50_bq"], " ref:", tn["ref_first50_bq"])
    print("TUMOR alt NM:", tn["alt_nm"], " ref NM:", tn["ref_nm"], " ref NM hist:", tn["ref_nm_hist"])
    print("TUMOR alt win_mm:", tn["alt_win_mm"], " ref win_mm:", tn["ref_win_mm"])
    print("TUMOR alt fragments (start,mate):", tn["alt_fragments"])
    print("TUMOR alt reads:", json.dumps(tn["alt_reads"], indent=1))
    print("TUMOR ref bq-at-site hist:", tn["ref_bq_at_site_hist"], " ref bq<20 frac:", tn["bq11_ref_reads_frac"])
    print("TUMOR oth bases:", tn["oth_bases"])
    print("NORMAL n_alt:", nn["n_alt"], " n_ref:", nn["n_ref"], " alt:", nn["alt_reads"])


if __name__ == "__main__":
    main()