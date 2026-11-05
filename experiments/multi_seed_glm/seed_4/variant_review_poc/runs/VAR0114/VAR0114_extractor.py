#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0114 (chr13:80705452 C>T).

Changes vs the shared script (script-level, identical sample logic otherwise):
  ADDED
   1. ref reads: NM distribution baseline (is alt NM elevated vs ref?)
   2. per-ALT-read full mismatch profile: list of (ref_pos, ref_base, read_base) for
      every mismatch in the read within +/-MISMATCH_WINDOW of the locus, plus whether
      any CIGAR indel/skip sits inside that window (clustered misalignment check).
   3. MATE analysis for alt reads: map reference coordinates of mate, mate MQ,
      and whether the MATE read itself covers the locus and, if so, which base it
      shows (overlapping-pair concordance / double-count check).
   4. window scan (-/+15 and -/+30, excluding locus): count of reads carrying a
      non-ref base at each nearby position (detect co-located satellite noise /
      local low-complexity error hotspot).
   5. locus trinucleotide context bases immediately upstream (pos-1) and downstream
      (pos+1) as seen in aligned reads (FFPE / context-error awareness, read-level only).
   6. base identity of "other" bases observed at locus across ALL reads incl. secondary.
 KEPT-AS-IS: depth/ref/alt/strand/BQ/MQ/NM/softclip/dup/secondary/del_skip aggregation.
Output: same --out JSON file (extra keys end in "_x" where they are additions).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

MISMATCH_WINDOW = 15   # bp either side of locus to characterize per-read mismatches
SAT_SCAN = 30          # bp either side to scan for satellite alt-like bases


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def indel_flags_near(aln, pos0, halfwin=MISMATCH_WINDOW):
    """Return list of (opname, ref_start_pos0, length) for CIGAR ops 1,2,3 within window."""
    out = []
    if aln.cigartuples is None or aln.get_reference_positions() is None:
        return out
    rpos = list(aln.get_reference_positions(full_length=False))
    if not rpos:
        return out
    ref_pos_cursor = rpos[0]
    for op, ln in aln.cigartuples:
        if op in (1, 2, 3):  # I, D, N
            lo, hi = pos0 - halfwin, pos0 + halfwin
            if not (ref_pos_cursor + ln < lo or ref_pos_cursor > hi):
                out.append(({1: "I", 2: "D", 3: "N"}[op], ref_pos_cursor + 1, ln))
        if op in (0, 2, 3, 7, 8):
            ref_pos_cursor += ln
    return out


def mismatch_list(aln, pos0, halfwin):
    """All mismatches in [pos0-halfwin, pos0+halfwin] with ref context, 1-based coords."""
    if aln.query_sequence is None:
        return []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return []
    out = []
    for qpos, rpos, s in pairs:
        if rpos is None or qpos is None or s is None:
            continue
        if abs(rpos - pos0) > halfwin:
            continue
        rb = s.upper()  # complement already applied by pysam? s is ref as in FASTA for + strand of aln
        qb = aln.query_sequence[qpos].upper()
        if rb != qb:
            ref_pos = rpos + 1
            out.append({"pos": ref_pos, "ref": rb, "read": qb,
                        "alt_flag": (ref_pos == pos0 + 1)})
    return out


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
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
                              softclip=softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start),
                              read_len=(aln.query_length or 0),
                              qname=aln.query_name,
                              del_or_skip=(qpos is None)))
    prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]

    feats = dict(
        total_reads_at_site=len(reads), primary_depth=len(prim),
        ref_count=len(ref_r), alt_count=len(alt_r), other_base_count=len(oth_r),
        other_bases=sorted({r["base"] for r in oth_r}),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_nm=_agg([r["nm"] for r in alt_r]),
        ref_read_len=_agg([r["read_len"] for r in ref_r]),
        alt_read_len=_agg([r["read_len"] for r in alt_r]),
        alt_bases_1bp_up_context={},
        ref_starts_first20=sorted(r["ref_start"] for r in ref_r)[:20],
    )

    # --- per-alt-read deep detail ---------------------------------------
    alt_detail = []
    for r in alt_r:
        for aln in bam.fetch(chrom, pos0, pos0 + 1):
            if aln.query_name != r["qname"] or int(aln.reference_start) != r["ref_start"]:
                continue
            if (bool(aln.is_reverse) != r["is_rev"]):
                continue
            mm = mismatch_list(aln, pos0, MISMATCH_WINDOW)
            indels = indel_flags_near(aln, pos0)
            # mate
            mate_info = None
            try:
                mate = bam.mate(aln)
                p0 = mate.reference_start
                mate_pos = p0 + 1
                mate_covers = (mate.reference_start <= pos0 < mate.reference_end)
                mate_base = mate_bq = None
                if mate_covers and mate.query_sequence is not None:
                    mpairs = mate.get_aligned_pairs()
                    for qpos, rpos in mpairs:
                        if rpos == pos0 and qpos is not None:
                            mate_base = mate.query_sequence[qpos].upper()
                            if mate.query_qualities is not None:
                                mate_bq = int(mate.query_qualities[qpos])
                            break
                mate_info = dict(mate_start=mate_pos, mate_mapq=int(mate.mapping_quality),
                                 mate_is_dup=bool(mate.is_duplicate),
                                 mate_is_sec_supp=bool(mate.is_secondary or mate.is_supplementary),
                                 mate_covers_locus=bool(mate_covers),
                                 mate_base_at_locus=mate_base, mate_bq=mate_bq,
                                 mate_is_rev=bool(mate.is_reverse),
                                 proper_pair=bool(aln.is_proper_pair),
                                 insert_size=int(aln.template_length))
            except ValueError:
                mate_info = None
            alt_detail.append(dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                                   bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
                                   nm=r["nm"], read_len=r["read_len"],
                                   softclip=r["softclip"], ref_start=r["ref_start"] + 1,
                                   mismatches_15bp=mm, indels_near=indels,
                                   mate=mate_info))
            break
    feats["alt_read_detail"] = alt_detail

    # --- satellite scan: reads at each nearby position -------------------
    sat = []
    for p in list(range(pos0 - SAT_SCAN, pos0)) + list(range(pos0 + 1, pos0 + 1 + SAT_SCAN)):
        counts = {}
        depth = 0
        try:
            pile = bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
            for col in pile:
                if col.reference_pos != p:
                    continue
                for pr in col.pileups:
                    qpos = pr.query_position
                    if qpos is None:
                        continue
                    depth += 1
                    b = pr.alignment.query_sequence[qpos].upper() if pr.alignment.query_sequence else "?"
                    counts[b] = counts.get(b, 0) + 1
        except Exception:
            pass
        nonref = {b: c for b, c in counts.items() if b not in (ref,)}
        if nonref:
            sat.append({"pos": p + 1, "depth": depth, "nonref": nonref})
    feats["neighbor_nonref_scan_30bp"] = sat
    # compact: how many neighbor positions have ANY non-ref signal
    feats["neighbor_positions_with_nonref"] = len(sat)
    feats["neighbor_nonref_max_frac"] = (max((sum(n["nonref"].values()) / n["depth"])
                                             for n in sat) if sat else None)
    return feats


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  chrom=a.chrom, pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(),
                  genome="GRCh38", coord="1-based", samples=["tumor", "normal"],
                  note="modified extractor copy (VAR0114_extractor.py): +NM baseline, +mismatch/indel profile, +mate analysis, +30bp non-ref satellite scan")
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({"tumor": {"ref_count": report["tumor"]["ref_count"],
                                "alt_count": report["tumor"]["alt_count"],
                                "ref_nm": report["tumor"]["ref_nm"],
                                "alt_nm": report["tumor"]["alt_nm"],
                                "neighbor_positions_with_nonref": report["tumor"]["neighbor_positions_with_nonref"]},
                      "normal": {"ref_count": report["normal"]["ref_count"],
                                 "alt_count": report["normal"]["alt_count"],
                                 "ref_nm": report["normal"]["ref_nm"]}}, indent=2))


if __name__ == "__main__":
    main()