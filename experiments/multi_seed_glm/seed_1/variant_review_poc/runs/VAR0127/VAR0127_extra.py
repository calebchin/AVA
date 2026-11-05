#!/usr/bin/env python
"""VAR0127 extra views: appended features on top of the shared extractor.

Changes vs. shared script (imported here, not modified in place):
  1. Identify the NORMAL 'other' base(s) with base quality.
  2. Tumor ref-read NM baseline (median/mean/max) for comparison vs alt reads.
  3. Full per-read table for tumor ref reads (strand/bq/mapq/nm) - baseline compare.
  4. Tumor alt reads: read-level detail incl. mate start, mate chrom, insert size,
     query position of alt base, read length - fragment/pos spread check.
  5. Local reference sequence context (ref bases pos-10..pos+10 via pileup consensus
     from reads, plus per-base agreement) - homopolymer/repeat context check.
  6. Indel within +/-10bp: any indel CIGAR ops in reads overlapping window (tumor+normal).
  7. Normal reads at site: any alt allele among ALL reads incl. secondary/supp, at BQ>=20.
"""
import sys, os, json, statistics as st
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr20", 9768034, "C", "A"
POS0 = POS1 - 1


def reads_at(bam, pad=0):
    out = []
    for col in bam.pileup(CHROM, POS0 - pad, POS0 + 1 + pad, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.mapping_quality == 0 or a.is_unmapped or a.is_qcfail:
                pass
            out.append((col.reference_pos, pr, a))
    return out


def site_reads(bam):
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            base = bq = None
            if qp is not None and a.query_sequence is not None:
                base = a.query_sequence[qp].upper()
                bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            recs.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                             rev=a.is_reverse, nm=nm, qp=qp,
                             dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                             qcfail=a.is_qcfail, start=int(a.reference_start),
                             mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
                             same_mate=False, tlen=int(a.template_length)))
    return recs


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def indel_window(bam, pad=10):
    """Count reads carrying insertion/deletion CIGAR ops in [POS0-pad, POS0+pad]."""
    ins = del_ = 0
    reads_seen = 0
    for col in bam.pileup(CHROM, POS0 - pad, POS0 + pad + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.cigartuples is None:
                continue
            rstart, rend = a.reference_start, a.reference_end
            if rend < POS0 or rstart > POS0:
                continue
            reads_seen += 1
            for op, l in a.cigartuples:
                if op == 1:
                    ins += 1
                elif op == 2:
                    del_ += 1
    # per-read counts: count reads with any indel instead of total ops
    n_indel_reads = 0
    seen = set()
    for col in bam.pileup(CHROM, POS0 - pad, POS0 + pad + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.qname in seen:
                continue
            if a.cigartuples is None:
                continue
            if a.reference_end < POS0 or a.reference_start > POS0:
                continue
            if any(op in (1, 2) for op, _ in a.cigartuples):
                n_indel_reads += 1
                seen.add(a.qname)
    return dict(reads_overlapping_window=reads_seen, reads_with_indel=sorted(seen).__len__())


def ref_context(bam, pad=10):
    """Per-position count of A,C,G,T,indel over window from primary reads."""
    ctx = {}
    for p in range(POS0 - pad, POS0 + pad + 1):
        counts = {}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None:
                    counts["del/skip"] = counts.get("del/skip", 0) + 1
                    continue
                b = a.query_sequence[qp].upper()
                counts[b] = counts.get(b, 0) + 1
        ctx[p + 1] = counts
    return ctx


def main():
    out = dict(variant="VAR0127", pos=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    tw = site_reads(bam_access.open_tumor())
    tw.close if False else None
    tbam = bam_access.open_tumor()
    nbam = bam_access.open_normal()
    t = site_reads(tbam)
    n = site_reads(nbam)

    def prim(rs):
        return [r for r in rs if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])]

    tp, np_ = prim(t), prim(n)
    t_alt = [r for r in tp if r["base"] == ALT]
    t_ref = [r for r in tp if r["base"] == REF]
    n_other = [r for r in np_ if r["base"] not in (REF, ALT)]
    t_other = [r for r in tp if r["base"] not in (REF, ALT)]

    out["normal_other_bases"] = [dict(base=r["base"], bq=r["bq"], mapq=r["mapq"],
                                      rev=r["rev"], nm=r["nm"]) for r in n_other]
    out["tumor_other_bases"] = [dict(base=r["base"], bq=r["bq"], mapq=r["mapq"]) for r in t_other]
    out["tumor_ref_nm"] = agg([r["nm"] for r in t_ref])
    out["tumor_nm_hist"] = {str(k): v for k, v in
                            [(k, sum(1 for r in tp if r["nm"] == k)) for k in sorted({r["nm"] for r in tp})]}
    out["normal_nm_hist"] = {str(k): v for k, v in
                             [(k, sum(1 for r in np_ if r["nm"] == k)) for k in sorted({r["nm"] for r in np_})]}
    out["tumor_alt_read_detail"] = [r for r in t_alt]
    out["tumor_ref_read_detail"] = [dict(strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"],
                                         nm=r["nm"], start=r["start"], tlen=r["tlen"]) for r in t_ref]
    # alt reads: query position within read
    qlens = []
    for col in tbam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.query_sequence is None:
                continue
            qlens.append((a.query_name, len(a.query_sequence),
                          pr.query_position, a.query_sequence[pr.query_position].upper()
                          if pr.query_position is not None else None))
    out["read_lengths_and_qpos"] = qlens
    out["tumor_indel_window"] = indel_window(tbam, 10)
    out["normal_indel_window"] = indel_window(nbam, 10)
    out["tumor_ref_context_plus10"] = ref_context(tbam, 10)
    out["normal_ref_context_plus10"] = ref_context(nbam, 10)
    # normal alt check incl. non-primary, BQ>=20 filter sensitivity
    n_all_alt = [dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], dup=r["dup"], sec=r["sec"],
                      supp=r["supp"]) for r in n if r["base"] == ALT]
    out["normal_all_reads_alt_incl_nonprimary"] = n_all_alt
    # mate pairing of alt reads: same fragment overlapping?
    starts = sorted({r["start"] for r in t_alt})
    mates = [r["mate_start"] for r in t_alt]
    out["tumor_alt_starts"] = starts
    out["tumor_alt_mate_starts"] = mates
    out["tumor_alt_tlen"] = agg([abs(r["tlen"]) for r in t_alt])
    out["tumor_alt_qp"] = [r["qp"] for r in t_alt]

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0127/extra_features.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    tbam.close(); nbam.close()
    print(json.dumps({k: out[k] for k in ["normal_other_bases", "tumor_other_bases",
                                          "tumor_ref_nm", "tumor_nm_hist", "normal_nm_hist",
                                          "tumor_indel_window", "normal_indel_window",
                                          "tumor_alt_tlen", "tumor_alt_qp",
                                          "normal_all_reads_alt_incl_nonprimary"]}, indent=2, default=str))


if __name__ == "__main__":
    main()