#!/usr/bin/env python
"""VAR0326 modified extractor copy (my own, per task instructions).

Based on the shared extract_pileup_features.py. Changes I made (all additive):
  1. Also report NM/baseq/mapq stats for REF reads (ref_nm) so the single alt
     read's NM=2 can be compared against the local background.
  2. For the alt read(s), report the positions of ALL mismatches vs reference
     within the read (from get_aligned_pairs + query sequence), so I can see
     whether the second mismatch sits near the variant read position.
  3. A local mismatch-burden window: within +/-15 bp of the locus, count how
     many primary reads carry ANY non-ref base (per position), and total
     non-ref bases in the window, per sample -- an estimate of the local
     sequencing-error background at ref positions.
  4. Per-read fragment-start uniqueness already in base; kept. Added alt read's
     mate info (mate mapped / proper pair) is already via proper_pair.

Nothing here reads anything beyond the two alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")  # shared read-only helper, per task instructions
import bam_access

WINDOW = 15  # +/- bp for local mismatch-burden window


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def alt_read_mismatches(aln, chrom, pos0):
    """Positions (1-based ref) of mismatches vs reference in this read."""
    out = []
    if aln.query_sequence is None:
        return out
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None:
            continue
        rseq = None
        try:
            rseq = aln.get_reference_sequence()
        except Exception:
            rseq = None
        if rseq and rpos >= aln.reference_start:
            try:
                refb = rseq[rpos - aln.reference_start].upper()
            except Exception:
                refb = None
        else:
            refb = None
        qb = aln.query_sequence[qpos].upper()
        if refb in "ACGT" and qb != refb:
            out.append(dict(pos=rpos + 1, query_base=qb, ref_base=refb,
                            bq=(int(aln.query_qualities[qpos])
                                if aln.query_qualities is not None else None),
                            dist_to_variant=abs(rpos - pos0)))
    return out


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    lo, hi = pos0 - WINDOW, pos0 + WINDOW + 1
    col_map = {}
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == pos0 and not col_map.get(pos0):
            col_map[pos0] = True
            for pr in col.pileups:
                aln = pr.alignment
                qpos = pr.query_position
                base = bq = end_dist = None
                if qpos is not None and aln.query_sequence is not None:
                    base = aln.query_sequence[qpos].upper()
                    if aln.query_qualities is not None:
                        bq = int(aln.query_qualities[qpos])
                    qlen = aln.query_length or len(aln.query_sequence)
                    end_dist = min(qpos, qlen - 1 - qpos)
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                                  is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                                  softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                                  is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                                  is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                                  ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                                  aln=aln, qpos=qpos))
    # window-level mismatch burden (any non-ref base within +/-15bp, primary reads)
    win_counts = {}
    win_total_nonref = 0
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == pos0 or not (lo <= p < hi):
            continue
        n_nonref = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qb = aln.query_sequence[qpos].upper()
            if qb not in ("A", "C", "G", "T"):
                continue
            rb = None
            if aln.reference_end and p >= aln.reference_start and p < aln.reference_end:
                try:
                    rb = aln.get_reference_sequence()[p - aln.reference_start].upper()
                except Exception:
                    rb = None
            if rb in ("A", "C", "G", "T") and qb != rb:
                n_nonref += 1
        win_counts[p + 1] = n_nonref
        win_total_nonref += n_nonref
    # read-level: for the alt read(s), all mismatches in the read
    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    denom = n_ref + n_alt
    vaf = round(n_alt / denom, 4) if denom else None
    alt_fwd = sum(1 for r in alt_r if not r["is_rev"]); alt_rev = n_alt - alt_fwd
    ref_fwd = sum(1 for r in ref_r if not r["is_rev"]); ref_rev = n_ref - ref_fwd
    distinct_starts = len({r["ref_start"] for r in alt_r})
    # read-level error burden: how many mismatched bases each read has within window
    reads_err_in_window = []
    for r in prim[:400]:
        aln = r.get("aln")
        if aln is None:
            continue
        nm_all = alt_read_mismatches(aln, chrom, pos0)
        in_win = [m for m in nm_all if -WINDOW <= m["pos"] - pos1 <= WINDOW]
        reads_err_in_window.append(len(in_win))
    feats = dict(
        primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth,
        vaf_from_reads=vaf, alt_strand_fwd=alt_fwd, alt_strand_rev=alt_rev,
        ref_strand_fwd=ref_fwd, ref_strand_rev=ref_rev,
        alt_baseq=_agg([r["bq"] for r in alt_r]), ref_baseq=_agg([r["bq"] for r in ref_r]),
        alt_mapq=_agg([r["mapq"] for r in alt_r]),
        ref_mapq=_agg([r["mapq"] for r in ref_r]),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_nm=_agg([r["nm"] for r in alt_r]),
        alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_readend_dist=_agg([r["end_dist"] for r in alt_r]),
        alt_distinct_fragment_starts=distinct_starts,
        window_bp=WINDOW,
        window_total_nonref_bases=win_total_nonref,
        window_nonref_by_pos=win_counts,
        reads_err_in_window=_agg(reads_err_in_window),
        alt_read_mismatches=[alt_read_mismatches(r["aln"], chrom, pos0)
                             for r in alt_r if r.get("aln")]
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
             ref_start=r["ref_start"]) for r in alt_r[:200]]
    keys = ("base", "bq", "mapq", "is_rev", "end_dist", "nm", "softclip", "is_dup",
            "is_secondary", "is_supp", "is_qcfail", "proper_pair", "ref_start",
            "del_or_skip")
    for r in prim:
        for k in keys:
            r.setdefault(k, r.get(k))
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom,
                  pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38",
                  coord="1-based", modified_copy_note="VAR0326 custom extractor: adds ref NM stats, alt-read full mismatch list, +/-15bp window mismatch burden",
                  samples=["tumor", "normal"])
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report["somatic_check"]))
    print("TUMOR ref_nm:", report["tumor"]["ref_nm"])
    print("TUMOR alt read mismatches:", report["tumor"]["alt_read_mismatches"])
    print("TUMOR window +/-15bp total nonref bases:", report["tumor"]["window_total_nonref_bases"])
    print("TUMOR per-read errors in window:", report["tumor"]["reads_err_in_window"])
    print("NORMAL window +/-15bp total nonref bases:", report["normal"]["window_total_nonref_bases"])
    print("NORMAL ref_nm:", report["normal"]["ref_nm"])


if __name__ == "__main__":
    main()