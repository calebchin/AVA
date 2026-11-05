#!/usr/bin/env python
"""Supplemental read-level scrutiny for VAR0151 chr20:4536762 C>A.
Derives features the base extractor does not emit:
  - background NM distribution for REF reads (both samples)
  - frequency of low BQ (<=20) bases among REF reads at this site
  - per-alt-read base identity context: mismatches within +/-15bp of the locus
  - pileup at neighboring positions +/-1..2 (other non-consensus bases)
Imports the shared read-only helper bam_access; writes nothing outside the workdir.
"""
import json, os, sys, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402

CHROM, POS, REF, ALT = "chr20", 4536762, "C", "A"
POS0 = POS - 1


def load(bam, chrom, pos0, window=200):
    reads = []
    for col in bam.pileup(chrom, pos0 - 1, pos0 + 2, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            reads.append(pr)
    # collect per-read info keyed by name
    return reads


def analyze(bam):
    out = {}
    # --- locus column (consume pileups inside the generator loop) ---
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in list(col.pileups):
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            rec = dict(name=a.query_name, rev=a.is_reverse, mapq=a.mapping_quality,
                       nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                       start=int(a.reference_start))
            qlen = a.query_length
            rec["end_dist"] = min(qpos, qlen - 1 - qpos)
            q = a.query_sequence[qpos].upper() if a.query_sequence else None
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            rec["base"], rec["bq"] = q, bq
            recs.append(rec)
    ref_recs = [r for r in recs if r["base"] == REF]
    alt_recs = [r for r in recs if r["base"] == ALT]
    nms = [r["nm"] for r in ref_recs if r["nm"] is not None]
    out["locus"] = dict(n_primary=len(recs), ref=len(ref_recs), alt=len(alt_recs),
                        ref_nm_median=st.median(nms) if nms else None,
                        ref_nm_mean=round(st.mean(nms), 2) if nms else None,
                        ref_nm_ge4=sum(1 for v in nms if v >= 4),
                        ref_nm_ge6=sum(1 for v in nms if v >= 6),
                        ref_bq_median=st.median([r["bq"] for r in ref_recs if r["bq"] is not None]),
                        ref_bq_le15=sum(1 for r in ref_recs if r["bq"] is not None and r["bq"] <= 15),
                        ref_bq_le20=sum(1 for r in ref_recs if r["bq"] is not None and r["bq"] <= 20),
                        alt_reads=alt_recs)
    # --- neighboring columns +-5bp: count non-ref bases (excluding locus) ---
    nb = {}
    for p in range(POS0 - 5, POS0 + 6):
        if p == POS0:
            continue
        cc = {}
        for c in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                            max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if c.reference_pos != p:
                continue
            for pr in c.pileups:
                if pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                qp = pr.query_position
                if qp is None or pr.alignment.query_sequence is None:
                    continue
                b = pr.alignment.query_sequence[qp].upper()
                cc[b] = cc.get(b, 0) + 1
        if cc:
            nb[p + 1] = cc
    out["neighbor_columns"] = nb
    # --- for each alt read: list mismatches within +-15bp of locus, with bq and context ---
    detail = []
    for r in alt_recs:
        pass  # alt reads identified below per-name
    return out


def per_read_mismatches(bam, names):
    """For the named alt reads, scan each read's aligned pairs within ±15bp of the
    locus and report mismatch bases/bq, to see whether the locus sits in a noisy patch."""
    res = {}
    for n in names:
        for seg in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
            if seg.query_name != n:
                continue
            pairs = seg.get_aligned_pairs()
            mm = []
            for qp, rp in pairs:
                if qp is None or rp is None:
                    continue
                if rp < POS0 - 15 or rp > POS0 + 15:
                    continue
                if seg.query_sequence is None:
                    continue
                b = seg.query_sequence[qp].upper()
                bq = int(seg.query_qualities[qp]) if seg.query_qualities is not None else None
                refb = seg.get_reference_sequence()[qp].upper() if seg.get_reference_sequence() else None
                # recompute expected ref base via pileup not available here; use sam ref seq
                if b and refb and b != refb:
                    mm.append(dict(p=rp + 1, base=b, ref=refb, bq=bq, dist=rp - POS0))
            res[n] = mm
            break
    return res


def main():
    tum = bam_access.open_tumor()
    nor = bam_access.open_normal()
    rep = {"tumor": analyze(tum), "normal": analyze(nor)}
    for samp in ("tumor", "normal"):
        names = [r["name"] for r in rep[samp]["locus"]["alt_reads"]]
        rep[samp]["alt_read_mismatch_detail"] = per_read_mismatches(
            {s: (tum if s == "tumor" else nor) for s in ("tumor", "normal")}[samp], names)
    # remove heavy per-read dicts from locus sections (already summarized in evidence.json)
    for samp in ("tumor", "normal"):
        al = rep[samp]["locus"].pop("alt_reads")
        rep[samp]["alt_read_brief"] = [{k: r[k] for k in ("name", "rev", "mapq", "nm", "bq", "end_dist")}
                                       for r in al]
    print(json.dumps(rep, indent=2, default=str))


if __name__ == "__main__":
    main()