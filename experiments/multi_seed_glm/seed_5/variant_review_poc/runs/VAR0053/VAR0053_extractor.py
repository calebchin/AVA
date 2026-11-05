#!/usr/bin/env python
"""Custom per-read deep-dive for VAR0053 chr19:31034174 C>T.

Changes vs shared extractor (VAR0053_extractor.py copy of extract_pileup_features.py):
  - dumps full per-read detail for EVERY read at the locus in a +/-10bp window
    (query offsets, cycle position of the variant, per-read mismatch positions,
    CIGAR, mate coordinates/strand, mate overlap status)
  - computes read-cycle distribution of the variant base for alt vs ref reads
  - computes BQ at the variant position vs BQ at adjacent read cycles for alt reads
  - clusters alt-read fragment/mate-start positions and reports a +-200bp window
    pileup of neighboring mismatches on alt reads vs a matched ref-read control
  - includes the normal's alt read detail
NOTE: evidence-only; no verdict emitted by this script.
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr19", 31034174
POS0 = POS - 1
REF, ALT = "C", "T"
W = 200  # window for neighbor mismatch scan


def cigar_str(a):
    return a.cigarstring


def mismatch_positions(aln, ref_seq_fetch=None):
    """Return list of (refpos, refbase, altbase, bq, qpos) for aligned mismatches."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(matches_only=True, with_seq=True)
    except Exception:
        return out
    for qpos, rpos, rb in pairs:
        if rb is None or qpos is None:
            continue
        b = aln.query_sequence[qpos].upper()
        if b != rb.upper():
            q = None
            if aln.query_qualities is not None:
                q = int(aln.query_qualities[qpos])
            out.append(dict(refpos=rpos + 1, refb=rb.upper(), readb=b, bq=q, qpos=qpos))
    return out


def dump(sample_name, bam):
    start = POS0 - W
    end = POS0 + W + 1
    reads = [r for r in bam.fetch(CHROM, start, end)]
    primary = [r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    at_site, alts, refs = [], [], []
    for a in primary:
        # find query pos at POS0
        qp = None
        for qpos, rpos in a.get_aligned_pairs():
            if rpos == POS0:
                qp = qpos
                break
        if qp is None:
            continue
        b = a.query_sequence[qp].upper() if a.query_sequence and qp < len(a.query_sequence) else None
        bq = int(a.query_qualities[qp]) if (a.query_qualities is not None and qp is not None and qp < len(a.query_qualities)) else None
        rec = dict(
            name=a.query_name, strand="-" if a.is_reverse else "+", base=b, bq=bq,
            mapq=int(a.mapping_quality), qpos=qp, qlen=a.query_length,
            dist_to_5p=qp, dist_to_3p=a.query_length - 1 - qp,
            ref_start=int(a.reference_start), ref_end=int(a.reference_end),
            cigar=cigar_str(a), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
            mate_rev=a.mate_is_reverse, proper=a.is_proper_pair, read1=a.is_read1,
        )
        at_site.append(rec)
        if b == ALT:
            alts.append((a, rec))
        elif b == REF:
            refs.append((a, rec))

    # alt-read deep detail
    alt_detail = []
    for a, rec in alts:
        mm = mismatch_positions(a)
        rec2 = dict(rec)
        rec2["mismatches_1kb"] = mm
        rec2["mm_count_in_window"] = len(mm)
        rec2["mm_other_than_variant"] = [
            {k: v for k, v in m.items() if m["refpos"] != POS} for m in mm if m["refpos"] != POS]
        alt_detail.append(rec2)

    ref_mm_counts = []
    ref_cycle_at_site = []
    for a, rec in refs:
        ref_mm_counts.append(rec["nm"])
        ref_cycle_at_site.append(rec["qpos"])

    # alt read BQ profile around variant cycle
    bq_profiles = []
    for a, rec in alts:
        qp = rec["qpos"]
        qs = a.query_qualities
        prof = [int(qs[i]) for i in range(max(0, qp - 10), min(len(qs), qp + 11))] if qs is not None else []
        bq_profiles.append(prof)

    summary = dict(
        sample=sample_name,
        reads_overlapping_site=len(at_site),
        alt_reads=len(alts),
        alt_detail=alt_detail,
        ref_nm_median=(st.median(ref_mm_counts) if ref_mm_counts else None),
        ref_cycle_at_site_min_max=([min(ref_cycle_at_site), max(ref_cycle_at_site)] if ref_cycle_at_site else None),
        alt_ref_cycle_at_site=[r["qpos"] for _, r in alts],
        alt_bq_profile_pm10=bq_profiles,
        alt_ref_starts=sorted(set(r["ref_start"] for _, r in alts)),
        alt_mate_starts=sorted(set(r["mate_start"] for _, r in alts if r["mate_start"] is not None)),
        alt_strands=[r["strand"] for _, r in alts],
        alt_read1_r2=[("R1" if r["read1"] else "R2") for _, r in alts],
        alt_dist_5p=[r["dist_to_5p"] for _, r in alts],
        alt_dist_3p=[r["dist_to_3p"] for _, r in alts],
        ref_cycles_all_median=(st.median(ref_cycle_at_site) if ref_cycle_at_site else None),
    )
    # neighbor-mismatch comparison: alt reads vs ref reads across the +-200bp window
    window = dict(
        sample=sample_name,
        pileup_snvs=[]  # positions where >=2 primary reads disagree with reference in window
    )
    # count mismatches per ref position using ref from aligned pairs of reads
    mismatch_by_pos_refcount = {}
    for a, rec in refs[:400]:
        for m in mismatch_positions(a):
            if abs(m["refpos"] - POS) <= W and m["refpos"] != POS:
                d = mismatch_by_pos_refcount.setdefault(m["refpos"], {"ref_reads_mismatch": 0, "alt_reads_mismatch": 0})
                d["ref_reads_mismatch"] += 1
    for a, rec in alts:
        for m in mismatch_positions(a):
            if abs(m["refpos"] - POS) <= W and m["refpos"] != POS:
                d = mismatch_by_pos_refcount.setdefault(m["refpos"], {"ref_reads_mismatch": 0, "alt_reads_mismatch": 0})
                d["alt_reads_mismatch"] += 1
    summary["window_mismatch_by_pos"] = {str(k): v for k, v in
                                          sorted(mismatch_by_pos_refcount.items()) if v["ref_reads_mismatch"] >= 2 or v["alt_reads_mismatch"] >= 2}
    return summary


def main():
    out = {}
    bt = bam_access.open_tumor()
    out["tumor"] = dump("tumor", bt)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = dump("normal", bn)
    bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0053/evidence_deep.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    # concise stdout
    for s in ("tumor", "normal"):
        d = out[s]
        print(f"== {s}: overlapping={d['reads_overlapping_site']} alt={d['alt_reads']}")
        for r in d["alt_detail"]:
            print("  ALT", json.dumps({k: r[k] for k in ("name", "strand", "base", "bq", "mapq", "qpos", "qlen", "dist_to_5p", "dist_to_3p", "ref_start", "ref_end", "cigar", "nm", "mate_start", "mate_rev", "read1", "proper")}, default=str))
            print("      other_mm:", json.dumps(r["mm_other_than_variant"], default=str))
        print("  alt cycles:", d["alt_ref_cycle_at_site"], "ref cycle med:", d["ref_cycles_all_median"], "ref cycles range:", d["ref_cycle_at_site_min_max"])
        print("  alt ref_starts:", d["alt_ref_starts"], "mate_starts:", d["alt_mate_starts"])
        print("  bq profile +/-10:", json.dumps(d["alt_bq_profile_pm10"], default=str))
        print("  window shared mismatches:", json.dumps(d["window_mismatch_by_pos"], default=str))


if __name__ == "__main__":
    main()