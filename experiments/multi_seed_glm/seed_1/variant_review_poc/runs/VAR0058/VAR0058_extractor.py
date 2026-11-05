#!/usr/bin/env python
"""VAR0058 custom extractor: base shared extractor + extra derived features.

Changes vs shared script (VAR0058_extractor.py copy):
  1. neighbor_pileup: base composition at pos-10..pos+10 in tumor and normal
     (detects local error clusters / nearby variant context).
  2. mate_concordance: for each alt read, fetch its mate and check whether the
     mate overlaps the locus and which base it carries (fragment-level support
     and overlap double-count detection).
  3. seq_context: +/-1 bp bases on each alt read around the variant position.
  4. all_alt_reads (not just first 200) with raw per-read detail.
Everything else (feature definitions, filters) kept identical to the shared tool.
Only touches bam_access alignment handles; reads no annotation/label files.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = 10


def base_at(aln, pos0):
    """(base, bq) carried by aln at reference pos0, else (None,None)."""
    if aln.reference_start is None or aln.query_sequence is None:
        return None, None
    if not (aln.reference_start <= pos0 < aln.reference_end):
        return None, None
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            b = aln.query_sequence[qpos].upper()
            q = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            return b, q
    return None, None  # del/skip/insert at this pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    chrom, pos0 = a.chrom, a.pos - 1

    def neighbor_pileup(bam):
        out = {}
        for dp in bam.pileup(chrom, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                             stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
            comp = {}
            for pr in dp.pileups:
                b, _ = base_at(pr.alignment, dp.reference_pos)
                if b:
                    comp[b] = comp.get(b, 0) + 1
            out[dp.reference_pos + 1] = comp
        return out

    def mate_view(bam, alt_reads):
        rows = []
        for r in alt_reads:
            aln, qpos, b, bq, ctx = r
            mate = None
            if aln.next_reference_name == aln.reference_name or aln.next_reference_id == aln.reference_id:
                try:
                    for m in bam.fetch(contig=chrom, start=aln.next_reference_start,
                                       end=aln.next_reference_start + 1):
                        if m.query_name == aln.query_name:
                            mate = m
                            break
                except (ValueError, OSError):
                    mate = None
            mb = mq = None
            mate_overlaps = False
            if mate is not None:
                mb, mq = base_at(mate, pos0)
                mate_overlaps = base_at(mate, pos0) != (None, None) or mate.reference_start <= pos0 < (mate.reference_end or 0)
            rows.append(dict(qname=aln.query_name, start=aln.reference_start + 1,
                             strand=("-" if aln.is_reverse else "+"),
                             read_base=b, read_bq=bq, mate_start=aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
                             mate_overlaps_locus=mate_overlaps, mate_base=mb, mate_bq=mq))
        return rows

    def collect(bam):
        site = []
        for dp in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                             max_depth=1_000_000, min_base_quality=0):
            if dp.reference_pos != pos0:
                continue
            for pr in dp.pileups:
                aln = pr.alignment
                qpos = pr.query_position
                b = bq = ctx = None
                if qpos is not None and aln.query_sequence is not None:
                    b = aln.query_sequence[qpos].upper()
                    qs = aln.query_qualities
                    bq = int(qs[qpos]) if qs is not None else None
                    prev_q = aln.query_sequence[qpos - 1].upper() if qpos > 0 else None
                    next_q = aln.query_sequence[qpos + 1].upper() if qpos + 1 < len(aln.query_sequence) else None
                    ctx = f"{prev_q}>{b}>{next_q}"
                if not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                    site.append((aln, qpos, b, bq, ctx))
        return site

    report = dict(variant_id=a.variant_id, locus=f"{chrom}:{a.pos}", ref=a.ref.upper(),
                  alt=a.alt.upper(), extra_features="neighbor_pileup, mate_concordance, seq_context")
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    for tag, bam in (("tumor", bt), ("normal", bn)):
        site = collect(bam)
        ref = a.ref.upper(); alt = a.alt.upper()
        alt_reads = [(aln, qpos, b, bq, ctx) for aln, qpos, b, bq, ctx in site if b == alt]
        nb = neighbor_pileup(bam)
        nb = {str(p): c for p, c in nb.items() if sum(c.values()) > 0}
        nonref_neighbor = {p: {k: v for k, v in c.items() if k not in ("A", "C", "G", "T")}
                           for p, c in nb.items()}
        report[tag] = dict(
            primary_depth=len(site),
            ref_count=sum(1 for s in site if s[2] == ref),
            alt_count=len(alt_reads),
            context_counts={f"{b}>{alt}": sum(1 for s in alt_reads if s[4] and s[4].split(">")[0] == b)
                            for b in ("A", "C", "G", "T") if any(s[4] and s[4].split(">")[0] == b for s in alt_reads)},
            alt_read_details=[dict(qname=aln.query_name, start=aln.reference_start + 1,
                                   strand=("-" if aln.is_reverse else "+"), bq=bq, ctx=ctx,
                                   mapq=int(aln.mapping_quality),
                                   mate_start=aln.next_reference_start + 1)
                              for aln, qpos, b, bq, ctx in alt_reads],
            neighbor_pileup=nb,
            neighbor_nonref_bases={p: c for p, c in nonref_neighbor.items() if c},
            qcfail_alt=sum(1 for s in site if s[2] == alt and s[0].is_qcfail),
        )
        if tag == "tumor" and alt_reads:
            report["tumor"]["mate_concordance"] = mate_view(bam, alt_reads)

    # fragment-level support: unique query names among alt reads
    names = set()
    for aln, _, _, _, _ in [(a, 0, 0, 0, 0) for a in []]:
        pass
    report["tumor"]["alt_supporting_qs"] = len({d["qname"] for d in report["tumor"]["alt_read_details"]})
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.get("tumor", {}).items() if k != "neighbor_pileup"}, indent=2))
    print("NEIGHBOR tumor nonref:", report["tumor"]["neighbor_nonref_bases"])
    print("NEIGHBOR normal nonref:", report["normal"]["neighbor_nonref_bases"])
    print("CONTEXT counts:", report["tumor"]["context_counts"])
    print("QNAMEs:", report["tumor"]["alt_supporting_qs"])


if __name__ == "__main__":
    main()