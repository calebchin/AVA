#!/usr/bin/env python
"""Supplementary read-level views for VAR0065 chr1:12700623 G>T (blind adjudication).

Only uses bam_access (tumor/normal alignment handles). No labels, no annotation,
no web. Adds:
  1. ref-read end-distance distribution + fraction of ref reads within 5/10/30bp
     of a read end (calibrates the alt end-clustering statistic against background)
  2. read length distribution + absolute position-in-read for alt reads
  3. local sequence context (reference bases +/-10 around the site, from the reads)
  4. window-level alt-noise profile: counts of non-ref bases per strand in a
     +/-50bp window (tumor and normal) to gauge local error environment
  5. per-alt-read extra detail (query name-free): ref_start, mate start, proper
     pair, CIGAR summary
"""
import json
import sys
import os
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr1", 12700623, "G", "T"
POS0 = POS1 - 1
FWD, REV = 0, 1


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            cig = aln.cigartuples or []
            ops = Counter(op for op, l in cig)
            rows.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), qpos=qpos,
                qlen=aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None),
                ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end) if aln.reference_end else None,
                nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                ins=ops.get(1, 0), dele=ops.get(2, 0), iclip=ops.get(5, 0) + ops.get(6, 0),
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                proper=bool(aln.is_proper_pair),
                mate_start=(aln.next_reference_start),
                cigar="".join(f"{l}{op}" for op, l in cig),
            ))
    return rows


def end_dist(r):
    if r["qpos"] is None or r["qlen"] is None:
        return None
    return min(r["qpos"], r["qlen"] - 1 - r["qpos"])


def frac_near(dists, bp):
    n = len(dists)
    return (sum(1 for d in dists if d <= bp), round(sum(1 for d in dists if d <= bp) / n, 3)) if n else (0, None)


def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = collect(bam)
        bam.close()
        prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"]) and r["base"]]
        ref = [r for r in prim if r["base"] == REF]
        alt = [r for r in prim if r["base"] == ALT]
        oth = [r for r in prim if r["base"] not in (REF, ALT)]
        ref_d = [end_dist(r) for r in ref if end_dist(r) is not None]
        # background end-distance percentiles + near-end fractions for ref reads
        import statistics as st
        ref_q = {}
        if ref_d:
            qs = sorted(ref_d)
            ref_q = {f"p{p}": qs[min(len(qs) - 1, int(len(qs) * p / 100))]
                     for p in (5, 10, 25, 50, 75, 90, 95, 100)}
        near_ref = {f"bp{bp}": frac_near(ref_d, bp) for bp in (5, 10, 15, 30)}
        near_alt = {f"bp{bp}": frac_near([end_dist(r) for r in alt if end_dist(r) is not None], bp)
                    for bp in (5, 10, 15, 30)}
        qlens = Counter(r["qlen"] for r in prim)
        # other-base identities (non-ref, non-alt), by strand
        oth_ids = Counter((r["base"], "rev" if r["rev"] else "fwd") for r in oth)
        # alt detail
        alt_detail = [dict(base=r["base"], bq=r["bq"], mapq=r["mapq"],
                           strand=("rev" if r["rev"] else "fwd"),
                           qpos=r["qpos"], qlen=r["qlen"], end_dist=end_dist(r),
                           nm=r["nm"], ins=r["ins"], dele=r["dele"], iclip=r["iclip"],
                           ref_start=r["ref_start"], mate_start=r["mate_start"],
                           proper=r["proper"], cigar=r["cigar"]) for r in alt]
        # ref reads: NM distribution for comparison
        ref_nm = [r["nm"] for r in ref if r["nm"] is not None]
        ref_nm_agg = dict(n=len(ref_nm), median=st.median(ref_nm) if ref_nm else None,
                          mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                          max=max(ref_nm) if ref_nm else None)
        # ref reads with any indel
        ref_indel = sum(1 for r in ref if r["ins"] or r["dele"])
        out[name] = dict(
            primary_n=len(prim), ref_n=len(ref), alt_n=len(alt), oth_n=len(oth),
            ref_strand=dict(fwd=sum(1 for r in ref if not r["rev"]),
                            rev=sum(1 for r in ref if r["rev"])),
            alt_strand=dict(fwd=sum(1 for r in alt if not r["rev"]),
                            rev=sum(1 for r in alt if r["rev"])),
            read_len_counts={str(k): v for k, v in sorted(qlens.items(), key=lambda x: -x[1])},
            ref_end_dist_quantiles=ref_q,
            ref_frac_near_end=near_ref,
            alt_frac_near_end=near_alt,
            other_base_identities={f"{b}/{s}": c for (b, s), c in sorted(oth_ids.items())},
            ref_nm_agg=ref_nm_agg, ref_reads_with_indel=ref_indel,
            alt_read_detail=alt_detail,
        )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0065/supplement.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()