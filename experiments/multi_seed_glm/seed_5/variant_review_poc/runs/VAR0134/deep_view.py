#!/usr/bin/env python
"""VAR0134 deep-dive: extra read-level features on top of the standard extractor.

Adds (blind, read-level only, using the bam_access helper):
  1. NM distribution + BQ of REF reads in tumor/normal (is NM=3 on alt reads unusual?)
  2. Full mismatch inventory of the 5 alt-tumor reads: other mismatched positions,
     their read-end distance, and their change type (C>T / G>A / other) -- are the alt
     reads' extra mismatches shared positions (systematic misalignment) or scattered?
  3. Background error spectrum: all mismatches carried by ALL tumor reads at this
     locus, tallied by change type and read strand (a C>T-on-forward skew = deamination/
     FFPE-like damage motif).
  4. Local reference context +/- 30bp around the locus (motif check, e.g. NCG / TCG).
  5. Whether mismatch positions within each alt read are shared across alt reads.
"""
import json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr9", 2503017
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0134/deep_features.json"

def fetch_reads(bam, pad=0):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=True):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr)
    return reads

def main():
    report = {}
    for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # local reference context: build via fetched reference through bam itself
        try:
            refseq = bam.get_reference_sequence(CHROM).upper()
        except Exception:
            refseq = None
        ctx = None
        if refseq and len(refseq) > POS0 + 31:
            lo, hi = max(0, POS0 - 30), POS0 + 30
            ctx = refseq[lo:hi + 1]
            report.setdefault("context", {})["ref_at_pos"] = refseq[POS0]
        report.setdefault("local_context_plusminus30", {})
        report["local_context_plusminus30"][sample] = ctx

        mism_all = collections.Counter()   # (strand, ref>alt) change types across all reads
        reads_info = []
        for pr in fetch_reads(bam):
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            strand = "-" if aln.is_reverse else "+"
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # per-read mismatch inventory using MD tag if present
            mm_positions = []
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            if md is not None:
                # parse MD: walk ref positions of aligned blocks
                q_aln_ref2q = {}
                for qo, ro in aln.get_aligned_pairs(matches_only=True):
                    q_aln_ref2q[ro] = qo
                import re
                idx, rpos = 0, aln.reference_start
                for tok in re.findall(r"(\d+)|(\^[A-Z]+)|([A-Z])", md):
                    if tok[0]:
                        rpos += int(tok[0])
                    elif tok[1]:
                        rpos += len(tok[1]) - 1
                    else:
                        qb = q_aln_ref2q.get(rpos)
                        if qb is not None:
                            rd = min(qb, qlen - 1 - qb)
                            mmb = aln.query_sequence[qb].upper()
                            mm_positions.append(dict(ref_pos=rpos, qpos=qb, end_dist=rd,
                                                     refbase=(tok[2] or "").upper(),
                                                     readbase=mmb, strand=strand))
                        rpos += 1
            reads_info.append(dict(name=aln.query_name, base=base, bq=bq, mapq=aln.mapping_quality,
                                   strand=strand, end_dist=end_dist, nm=nm, mm=mm_positions,
                                   start=int(aln.reference_start),
                                   is_dup=bool(aln.is_duplicate)))
            if base != report.get("ref_base", "C"):
                mism_all[(strand, f"{refseq[POS0] if refseq else '?'}>{base}")] += 1
        report[sample] = dict(n_reads=len(reads_info),
                              nm_all=dict(collections.Counter(r["nm"] for r in reads_info)),
                              bq_all_means=None,
                              reads=reads_info,
                              mismatch_change_counts={f"{s}|{c}": v for (s, c), v in mismatch_change_counts(reads_info).items()})
    with open(OUT, "w") as f:
        json.dump(report, f, indent=1)
    print("wrote", OUT)

def mismatch_change_counts(reads_info):
    """Count mismatch changes per read (each read's MD mismatches), grouped by strand:ref>read."""
    cnt = collections.Counter()
    for r in reads_info:
        for m in r["mm"]:
            cnt[(m["strand"], f"{m['refbase']}>{m['readbase']}")] += 1
    return cnt

main()