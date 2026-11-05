#!/usr/bin/env python
"""VAR0210 custom extractor -- copy of scripts/extract_pileup_features.py plus
per-read context features added for adjudication:
  - full mismatch map (ref pos, refbase->readbase, BQ, read-relative pos, cycle)
    for every read overlapping the locus
  - alt reads' mate/insert metadata
  - background mismatch/error profile of surrounding reads (do C>T errors at low
    BQ occur genome-wide here?)
Only reads the two alignment files via bam_access. No labels.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 85701892, "C", "T"
POS0 = POS1 - 1
FLANK = 60  # window for context mismatches


def read_mismatches(aln, fastaless=True):
    """List mismatches vs reference along the read using the MD/zigzag-free approach:
    use aln.get_aligned_pairs with pairs=True and compare to query; needs reference.
    Simpler: use aln.get_forward_qualities + mismatch positions from CIGAR M blocks
    compared against reference sequence obtained via bam.fetch sequence."""
    out = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    if seq is None:
        return out
    try:
        refseq = aln.get_reference_sequence().upper()  # requires fasta loaded via header
    except Exception:
        refseq = None
    if not refseq:
        return out
    qpos_iter = aln.get_aligned_pairs(matches_only=True)
    for q, r in qpos_iter:
        rb = refseq[r - aln.reference_start].upper() if 0 <= r - aln.reference_start < len(refseq) else None
        qb = seq[q].upper()
        if rb and qb and rb != qb:
            out.append(dict(rpos=r, ref=rb, alt=qb, bq=int(qual[q]) if qual else None,
                            qpos=q, reldist_from_end=min(q, len(seq) - 1 - q)))
    return out


def scan(bam):
    alt_reads, all_reads = [], []
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.reference_start is None:
            continue
        mm = read_mismatches(aln)
        at_site = [m for m in mm if m["rpos"] == POS0]
        rec = dict(ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
                   mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                   nm=(lambda t: int(t) if t is not None else None)((aln.get_tag("NM") if aln.has_tag("NM") else None)),
                   insert=int(aln.template_length), mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                   at_site=at_site, mism=mm, length=aln.query_length)
        all_reads.append(rec)
        if at_site and at_site[0]["alt"] == ALT:
            alt_reads.append(rec)
    return alt_reads, all_reads


def main():
    report = dict(variant_id="VAR0210", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
                  note="custom per-read context extractor")
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        alt_reads, all_reads = scan(bam)
        # background: mismatch profile of ALL reads in window
        all_mm = [m for r in all_reads for m in r["mism"]]
        ct_lt20 = sum(1 for m in all_mm if m["ref"] == "C" and m["alt"] == "T" and (m["bq"] or 99) < 20)
        ct_ge30 = sum(1 for m in all_mm if m["ref"] == "C" and m["alt"] == "T" and (m["bq"] or 0) >= 30)
        reads_w_site_depth = sum(1 for r in all_reads if r["ref_start"] <= POS0 < r["ref_end"])
        report[tag] = dict(
            reads_in_window=len(all_reads), alts_found=len(alt_reads),
            depth_est=reads_w_site_depth,
            background=dict(total_mism=len(all_mm),
                            ct_mism_bq_lt20=ct_lt20, ct_mism_bq_ge30=ct_ge30,
                            mism_by_bq_bucket={
                                f"{lo}-{hi}": sum(1 for m in all_mm if lo <= (m["bq"] or 0) <= hi)
                                for lo, hi in [(0, 9), (10, 19), (20, 29), (30, 41)]}),
            alt_reads=[dict(
                ref_start=r["ref_start"], mapq=r["mapq"], rev=r["rev"], nm=r["nm"],
                insert=r["insert"], mate_start=r["mate_start"], length=r["length"],
                site_bq=(r["at_site"][0]["bq"] if r["at_site"] else None),
                n_mm=len(r["mism"]),
                mism=[dict(rpos=m["rpos"], change=f"{m['ref']}>{m['alt']}", bq=m["bq"],
                           rel_end=m["reldist_from_end"]) for m in r["mism"]],
                lowbq_pos=[m["rpos"] for m in r["mism"] if (m["bq"] or 0) < 20]) for r in alt_reads])
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0210/evidence_context.json", "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "alt_reads"} for k, v in report.items() if k != "variant_id" and k != "locus" and k != "ref" and k != "alt" and k != "note"}, indent=2))
    for tag in ("tumor", "normal"):
        for r in report[tag]["alt_reads"]:
            print(tag, "ALT read start", r["ref_start"], "mapq", r["mapq"], "nm", r["nm"],
                  "siteBQ", r["site_bq"], "nmm", r["n_mm"], "lowbqpos", r["lowbq_pos"],
                  "mism", [(m["rpos"] - POS0, m["change"], m["bq"]) for m in r["mism"]])


if __name__ == "__main__":
    main()