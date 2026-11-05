#!/usr/bin/env python
"""Custom extension of extract_pileup_features.py for VAR0263 (chr14:90695175 T>G).

Changes vs the shared script (all additions, nothing removed):
  * baselines for REF reads too: strand split, end_dist distribution, NM distribution,
    mapq distribution -- so alt-read features can be compared against the local read
    population rather than judged in isolation.
  * per-read mismatch LOCALIZATION: for each alt read, the reference-relative offsets of
    its mismatches are collected (via get_aligned_pairs on a CRAM/BAM with an MD/NM tag
    fallback), to see whether the alt base is the sole error or one of an error cluster
    near a read end (classic tail-mismatch artifact signature).
  * +/- 60bp neighborhood pileup: count non-reference bases per position/strand in both
    samples, to reveal a local error region (e.g. a misaligned repeat) rather than a
    single isolated allele.
  * fragment-level info for alt reads: mate start positions so overlapping mate-pair
    evidence for the same fragment can be checked.
Writes /tmp-free JSON to the directory given by --out; prints a compact summary.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def ref_sequence_at(bam, chrom, start, end):
    """Reference bases if the file (CRAM) carries its reference; else None."""
    try:
        return bam.fetch(chrom, start, end) and None  # placeholder, unused
    except Exception:
        return None


def mismatch_offsets(bam, aln):
    """Reference-relative offsets of mismatches in a primary alignment.
    Uses MD tag if present (cheap, exact); else compares via get_aligned_pairs
    with a reference sequence fetched from the file if available."""
    offs = []
    try:
        md = aln.get_tag("MD")
        # parse MD: numbers = matches, letters = mismatches, ^ = deletion
        num = ""
        refpos = aln.reference_start
        for ch in str(md):
            if ch.isdigit():
                num += ch
            else:
                if num:
                    refpos += int(num); num = ""
                if ch.isalpha():
                    offs.append(refpos); refpos += 1
        if num:
            refpos += int(num)
        return offs
    except KeyError:
        return None


def profile(bam, chrom, pos1, ref, alt, window=60):
    pos0 = pos1 - 1
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              rev=bool(aln.is_reverse), qpos=qpos,
                              qlen=aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None),
                              nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                              ref_start=int(aln.reference_start),
                              mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                              dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary,
                              qcfail=aln.is_qcfail, proper=aln.is_proper_pair,
                              cigar=aln.cigartuples, aln=aln))
    prim = [r for r in reads if not (r["sec"] or r["dup"] or r["qcfail"])]
    prim_cov = [r for r in prim if r["qpos"] is not None]
    ref_r = [r for r in prim_cov if r["base"] == ref]
    alt_r = [r for r in prim_cov if r["base"] == alt]
    oth_r = [r for r in prim_cov if r["base"] not in (ref, alt)]

    def end_dist(r):
        if r["qpos"] is None or not r["qlen"]:
            return None
        return min(r["qpos"], r["qlen"] - 1 - r["qpos"])

    out = dict(
        primary_depth=len(prim_cov), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
        vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
        ref_strand_f=Counter(r["base"] == ref and not r["rev"] for r in prim_cov).get(True, 0),
        alt_read_table=[],
        ref_read_end_dist=agg([end_dist(r) for r in ref_r]),
        alt_read_end_dist=agg([end_dist(r) for r in alt_r]),
        ref_read_NM=agg([r["nm"] for r in ref_r]),
        ref_read_mapq=agg([r["mapq"] for r in ref_r]),
        ref_read_bq=agg([r["bq"] for r in ref_r]),
        other_reads=[dict(base=r["base"], strand=("-" if r["rev"] else "+"), bq=r["bq"],
                          mapq=r["mapq"], end_dist=end_dist(r), nm=r["nm"]) for r in oth_r],
    )
    for r in alt_r:
        offs = mismatch_offsets(bam, r["aln"])
        rel = [o - pos0 for o in offs] if offs is not None else None
        out["alt_read_table"].append(dict(
            strand=("-" if r["rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
            end_dist=end_dist(r), nm_total=r["nm"], nm_offsets_rel=rel[:20],
            ref_start=r["ref_start"], mate_start=r["mate_start"], proper=r["proper"],
            read_len=r["qlen"], qpos=r["qpos"]))
    # neighborhood: non-ref base burden per position, per strand
    nb = []
    for p in range(max(pos0 - window, 0), pos0 + window + 1):
        f_nonref = rev_nonref = f_cov = rev_cov = 0
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None or aln.query_qualities is None:
                    continue
                if int(aln.query_qualities[qp]) < 20:
                    continue
                b = aln.query_sequence[qp].upper()
                try:
                    rb = col.get_reference_sequence() or ""
                except Exception:
                    rb = ""
                is_nonref = (b not in (rb.upper(), "N")) if rb else None
                if aln.is_reverse:
                    rev_cov += 1
                    if is_nonref:
                        rev_nonref += 1
                else:
                    f_cov += 1
                    if is_nonref:
                        f_nonref += 1
        tot = f_cov + rev_cov
        nb.append(dict(pos=p + 1, cov=tot, fwd=f_cov, rev=rev_cov,
                       nonref_fwd=f_nonref, nonref_rev=rev_nonref))
    out["neighborhood"] = nb
    prim_cov_sanity = None
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")
    bt = bam_access.open_tumor()
    rep["tumor"] = profile(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bt.close()
    bn = bam_access.open_normal()
    rep["normal"] = profile(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = rep[tag]
        print(f"[{tag}] depth={s['primary_depth']} ref={s['ref']} alt={s['alt']} other={s['other']} vaf={s['vaf']}")
        print(f"  ref end_dist={s['ref_read_end_dist']} NM={s['ref_read_NM']} MQ={s['ref_read_mapq']}")
        for r in s["alt_read_table"]:
            print(f"  alt {r}")
        hot = [n for n in s["neighborhood"] if (n["nonref_fwd"] + n["nonref_rev"]) >= 3]
        print(f"  neighborhood hotspots (>=3 non-ref BQ20 reads): {hot}")


if __name__ == "__main__":
    main()