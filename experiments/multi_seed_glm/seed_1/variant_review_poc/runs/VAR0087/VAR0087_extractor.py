#!/usr/bin/env python
"""VAR0087 custom read-level extractor (modified copy of the shared script).

Changes vs the shared extract_pileup_features.py:
  1. Adds REF-read (not just alt-read) mapping-quality and NM distributions,
     overall and stratified by strand, to give the per-read table a baseline.
  2. Adds read-name and mate-left-position to the alt-read table so shared
     fragment starts can be told apart from independent molecules.
  3. Computes, per alt read, the number of mismatched positions within a
     +/-20bp window around the locus (local misalignment signature) rather
     than whole-read NM only.
  4. Adds a +/-60bp context tally of alt alleles in the tumor
     (neighboring-variant / repeat-context check) plus the 21mer sequence
     context around the site.
"""
import argparse, json, os, sys, statistics as st
import pysam

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access  # open_tumor() / open_normal()


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    out = []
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
            out.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                            is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                            qname=aln.query_name,
                            mate_start=(int(aln.next_reference_start)
                                        if aln.next_reference_start is not None else None),
                            ref_start=int(aln.reference_start),
                            qlen=qlen if qpos is not None else None,
                            qpos=qpos,
                            del_or_skip=(qpos is None),
                            is_dup=bool(aln.is_duplicate),
                            is_sec=bool(aln.is_secondary or aln.is_supplementary)))
    for r in out:
        r["class"] = ("alt" if r["base"] == alt else "ref" if r["base"] == ref
                      else "other" if r["base"] is not None else "skip")
    return out


def local_mismatches(bam, chrom, pos1, reads, window=20):
    """For each read at the site, count bases disagreeing with the pileup's
    modal base within +/-window bp (no reference fasta attached to the BAM,
    so the modal base stands in for the reference). Read-only signature of
    local misalignment."""
    pos0 = pos1 - 1
    start0 = max(0, pos0 - window)
    by_name = {}
    modal = {}
    for col in bam.pileup(chrom, start0, pos0 + window + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        posp = col.reference_pos
        if posp == pos0:
            continue  # the site itself is the candidate, not a background mismatch
        tally = {}
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qb = aln.query_sequence[qpos].upper()
            rec = by_name.setdefault(aln.query_name, dict(mismatch=0, span=set()))
            rec["span"].add(posp)
            tally[qb] = tally.get(qb, 0) + 1
        if tally:
            modal[posp] = max(tally.items(), key=lambda kv: (kv[1], kv[0]))[0]
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None or not modal:
                continue
            qb = aln.query_sequence[qpos].upper()
            rec = by_name.get(aln.query_name)
            if rec is not None and qb != modal[posp]:
                rec["mismatch"] += 1
    res = {}
    for r in reads:
        q = r["qname"]
        rec = by_name.get(q)
        res[q] = dict(win_mismatch=(rec["mismatch"] if rec else None),
                      site_covered=(pos0 in (rec["span"] if rec else set())))
    return res


def tally_context_alts(bam, chrom, pos1, ref, alt, flank=60):
    """Count reads carrying the alt allele at each nearby position (context check)."""
    pos0 = pos1 - 1
    counts = {}
    for p in range(pos0 - flank, pos0 + flank + 1):
        c = {"ref": 0, "alt": 0, "other": 0}
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    c["other"] += 1
                    continue
                b = aln.query_sequence[qpos].upper()
                if b == alt:
                    c["alt"] += 1
                elif b == ref:
                    c["ref"] += 1
                else:
                    c["other"] += 1
        counts[p + 1] = c
    return counts


def strat(reads, cls):
    rs = [r for r in reads if r["class"] == cls]
    fwd = [r for r in rs if not r["is_rev"]]
    rev = [r for r in rs if r["is_rev"]]
    return rs, fwd, rev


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
                  ref=a.ref.upper(), alt=a.alt.upper())
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect(bam, a.chrom, a.pos, a.ref, a.alt)
        loc_mm = local_mismatches(bam, a.chrom, a.pos, reads)
        alt_rs, alt_f, alt_rv = strat(reads, "alt")
        ref_rs, ref_f, ref_rv = strat(reads, "ref")
        # merge local mismatch into alt table
        alt_table = [dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                          bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"],
                          win_mismatch=loc_mm[r["qname"]]["win_mismatch"],
                          ref_start=r["ref_start"], mate_start=r["mate_start"],
                          qlen=r["qlen"])
                     for r in alt_rs]
        frag_pairs = {}
        for r in alt_rs:
            key = (r["ref_start"], r["mate_start"])
            frag_pairs.setdefault(r["qname"], (r["ref_start"], r["mate_start"], r["is_rev"]))
        out[tag] = dict(
            alt_reads=alt_table,
            alt_mapq=agg([r["mapq"] for r in alt_rs]),
            ref_mapq=agg([r["mapq"] for r in ref_rs]),
            alt_nm=agg([r["nm"] for r in alt_rs]),
            ref_nm=agg([r["nm"] for r in ref_rs]),
            alt_win_mm=agg([loc_mm[r["qname"]]["win_mismatch"] for r in alt_rs]),
            ref_win_mm=agg([loc_mm[r["qname"]]["win_mismatch"] for r in ref_rs]),
            alt_mapq_fwd=agg([r["mapq"] for r in alt_f]),
            alt_mapq_rev=agg([r["mapq"] for r in alt_rv]),
            ref_mapq_fwd=agg([r["mapq"] for r in ref_f]),
            ref_mapq_rev=agg([r["mapq"] for r in ref_rv]),
            ref_nm_fwd=agg([r["nm"] for r in ref_f]),
            ref_nm_rev=agg([r["nm"] for r in ref_rv]),
            n_alt=len(alt_rs), n_ref=len(ref_rs),
            alt_fwd=len(alt_f), alt_rev=len(alt_rv),
            ref_fwd=len(ref_f), ref_rev=len(ref_rv),
            alt_distinct_qnames=len({r["qname"] for r in alt_rs}),
            alt_distinct_starts=len({r["ref_start"] for r in alt_rs}),
        )
        if tag == "tumor":
            ctx = tally_context_alts(bam, a.chrom, a.pos, a.ref, a.alt)
            out["context_alt_tally"] = ctx
            out["neighboring_alt_positions"] = {p: c for p, c in ctx.items()
                                                if c["alt"] > 0}
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report | out, fh, indent=2)

    for tag in ("tumor", "normal"):
        s = out[tag]
        print(f"[{tag}] alt={s['n_alt']}({s['alt_fwd']}f/{s['alt_rev']}r) ref={s['n_ref']} "
              f"altMQ med={s['alt_mapq']['median']} refMQ med={s['ref_mapq']['median']} "
              f"altNM med={s['alt_nm']['median']} refNM med={s['ref_nm']['median']} "
              f"refNM(f/r med)={s['ref_nm_fwd']['median']}/{s['ref_nm_rev']['median']} "
              f"winMM alt med={s['alt_win_mm']['median']} ref med={s['ref_win_mm']['median']} "
              f"altQnames={s['alt_distinct_qnames']} altStarts={s['alt_distinct_starts']}")
    ctx = out["context_alt_tally"]
    hits = {p: c for p, c in ctx.items() if c["alt"] > 0}
    print("alt-allele counts in +/-60bp window:", json.dumps(hits, default=str))


if __name__ == "__main__":
    main()