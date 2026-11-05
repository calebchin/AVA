#!/usr/bin/env python
"""Derived read-level features for VAR0013 chr19:11556735 T>C, written for my
own adjudication. Uses only bam_access handles. No external data.
Adds vs shared extractor:
  - NM distribution of REF reads (baseline so alt NM 2-3 can be judged)
  - query names/flags/mate coords of alt reads (are the 2 same-ref_start
    alt reads overlapping mates of ONE fragment => one molecule?)
  - per-column minor-allele profile in a +/-10bp window (local noise)
"""
import json
import sys
import os
import statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1


def col_profile(bam, pos0, pos1_excl):
    """pos0..pos1_excl: per-column base counts among primary-quality reads."""
    cols = {}
    for col in bam.pileup(CHROM, pos0, pos1_excl, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (pos0 <= p < pos1_excl):
            continue
        counts = {}
        nq = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            seq = a.query_sequence
            if seq is None:
                continue
            bq = a.query_qualities[pr.query_position] if a.query_qualities is not None else None
            b = seq[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
            if bq is not None and bq >= 25:
                nq += 1
        cols[p] = dict(counts=counts, n_hq=nq)
    return cols


def alt_detail(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.query_sequence[pr.query_position].upper() != ALT:
                continue
            try:
                a.mate
            except Exception:
                pass
            out.append(dict(
                qname=a.query_name, flag=a.flag, rev=a.is_reverse,
                ref_start=int(a.reference_start), ref_end=int(a.reference_end)
                if a.reference_end else None,
                cigar=a.cigarstring, mapq=int(a.mapping_quality),
                nm=str(a.get_tag("NM")) if a.has_tag("NM") else None,
                bq_here=int(a.query_qualities[pr.query_position]) if a.query_qualities else None,
                mate_chrom=a.next_reference_name if a.next_reference_id >= 0 else None,
                mate_pos=None, tlen=int(a.template_length),
                mate_unmapped=a.mate_is_unmapped if a.mate_is_unmapped is not None else None))
    # mate positions
    names = {}
    for r in out:
        names.setdefault(r["qname"], []).append(r)
    return out, names


def ref_nm(bam):
    nms = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.query_sequence[pr.query_position].upper() != REF:
                continue
            if a.has_tag("NM"):
                nms.append(int(a.get_tag("NM")))
    return nms


def summarize(name, vals):
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=min(vals), max=max(vals))


def main():
    report = dict(locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}", note="derived features only; no verdict")
    for tag, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        # 1) local window noise (+/-10bp)
        cols = col_profile(bam, POS0 - 10, POS0 + 11)
        win = {}
        for p in sorted(cols):
            c = cols[p]["counts"]
            tot = sum(c.values())
            cons_b, cons_n = max(c.items(), key=lambda kv: kv[1]) if c else ("-", 0)
            minor = {b: n for b, n in c.items() if b != cons_b}
            win[str(p - POS0)] = dict(depth=tot, consensus=cons_b,
                                      minor_total=sum(minor.values()),
                                      minor=minor)
        # 2) alt reads detail
        alts, groups = alt_detail(bam)
        # 3) ref NM baseline
        nms = ref_nm(bam)
        hist = {}
        for v in nms:
            hist[str(v)] = hist.get(str(v), 0) + 1
        report[tag] = dict(ref_nm=summarize(tag + "_ref_nm", nms),
                           ref_nm_hist=hist,
                           n_reads_primary_depth=len(nms),
                           window=win,
                           alt_reads=alts, alt_read_groups={k: [dict(qname=r["qname"], flag=r["flag"],
                                                                     rev=r["rev"], start=r["ref_start"],
                                                                     end=r["ref_end"], tlen=r["tlen"])
                                                              for r in v]
                                                            for k, v in groups.items()})
        bam.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "derived_features.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        print(f"== {tag.upper()} ref NM: {report[tag]['ref_nm']}")
        for k, v in report[tag]["alt_read_groups"].items():
            print(f"  group {k}: {v}")


if __name__ == "__main__":
    main()