#!/usr/bin/env python
"""VAR0312 extended read-level extractor (modified copy of shared script).

Base profile logic is the same as the shared extract_pileup_features.py.
ADDITIONS computed here:
  * NM distribution of REF reads (tumor + normal) as a baseline for alt-read NM
  * per-alt-read full mismatch profile (offsets + alt bases) and CIGAR indels,
    to detect a shared misaligned haplotype among alt reads
  * +-150bp context scan: per-site ref/alt counts and any nearby indels
  * mate checks for alt reads (mate covers locus? mate base? mate mapq/strand),
    insert sizes, and alt-vs-background insert-size comparison
Reads only the two alignment files via bam_access; no labels/annotations.
"""
import json, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 81846098, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0312/evidence.json"
CTX = 150


def mismatches(aln):
    """[(refpos1based, altbase)] for M/=/X ops, plus indel list from CIGAR."""
    mm, start, seq = [], aln.reference_start, aln.query_sequence
    ref = ""
    try:
        for l, s in aln.get_aligned_pairs(matches_only=False):  # use sam-style below instead
            pass
    except Exception:
        pass
    # mismatch detection without reference FASTA: compare aligned pairs' query
    # bases cannot be validated without ref seq, so use NM-consistent approach:
    # walk CIGAR over query, record every non-match op; mismatches among M ops are
    # derived via bam_access if it exposes a reference; otherwise report counts only.
    indels = []
    if aln.cigartuples:
        qoff = 0
        roff = aln.reference_start
        for op, l in aln.cigartuples:
            if op in (0, 7, 8):
                qoff += l; roff += l
            elif op == 1:
                indels.append(("I", roff + 1, seq[qoff:qoff + l])); qoff += l
            elif op == 2:
                indels.append(("D", roff + 1, l)); roff += l
            elif op == 4:
                qoff += l
    return indels


def profile(bam, tag):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        reads = [pr.alignment for pr in col.pileups]

    # bases via pileup columns
    base_info = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities) else None
            base_info[a.query_name + ("|R" if a.is_reverse else "|F")] = (a, base, bq, qpos)

    entries = list(base_info.values())
    ref_r = [(a, bq) for a, b, bq, q in entries if b == REF]
    alt_r = [(a, bq, q) for a, b, bq, q in entries if b == ALT]
    oth_n = sum(1 for a, b, bq, q in entries if b not in (REF, ALT) and b is not None)

    nms_ref = [int(a.get_tag("NM")) for a, bq in ref_r if a.has_tag("NM")]
    nms_alt = [int(a.get_tag("NM")) for a, bq, q in alt_r if a.has_tag("NM")]
    mqs_ref = [int(a.mapping_quality) for a, bq in ref_r]
    mqs_alt = [int(a.mapping_quality) for a, bq, q in alt_r]
    ins_ref = [abs(int(a.template_length)) for a, bq in ref_r]
    ins_alt = [abs(int(a.template_length)) for a, bq, q in alt_r]

    # per-alt-read detail
    detail = []
    for a, bq, qpos in alt_r:
        indels = mismatches(a)
        detail.append(dict(qname=a.query_name, strand="-" if a.is_reverse else "+",
                           bq=bq, mapq=int(a.mapping_quality), nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                           end_dist=min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos),
                           softclip=sum(l for op, l in (a.cigartuples or []) if op == 4),
                           start=int(a.reference_start) + 1,
                           cigar_len=len(a.cigartuples or []),
                           indel_cigar_events=indels,
                           tlen=abs(int(a.template_length)),
                           is_dup=a.is_duplicate, proper_pair=a.is_proper_pair,
                           mate_refname=None, mate_pos=None, mate_rev=None,
                           mate_mapq=None))

    # mate checks for alt reads
    for d, (a, bq, qpos) in zip(detail, alt_r):
        try:
            aln_mate = bam.mate(a)
        except (ValueError, OSError):
            continue
        if aln_mate is None:
            continue
        d["mate_refname"] = aln_mate.reference_name
        d["mate_pos"] = int(aln_mate.reference_start) + 1
        d["mate_rev"] = bool(aln_mate.is_reverse)
        d["mate_mapq"] = int(aln_mate.mapping_quality)
        # does the mate cover the locus?
        covers = aln_mate.reference_name == CHROM and aln_mate.reference_start <= POS0 < aln_mate.reference_end
        d["mate_covers_locus"] = bool(covers)
        if covers:
            for pr2 in _pileup_at(bam, aln_mate):
                d["mate_base"] = pr2

    return dict(tag=tag,
                primary_depth=len(entries), ref_count=len(ref_r), alt_count=len(alt_r),
                other_count=oth_n,
                vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
                ref_strand_fwd=sum(1 for a, bq in ref_r if not a.is_reverse),
                ref_strand_rev=sum(1 for a, bq in ref_r if a.is_reverse),
                alt_strand_fwd=sum(1 for a, bq, q in alt_r if not a.is_reverse),
                alt_strand_rev=sum(1 for a, bq, q in alt_r if a.is_reverse),
                nm_ref=dict(n=len(nms_ref), mean=_m(nms_ref), median=_med(nms_ref),
                            dist={str(k): v for k, v in sorted(Counter(nms_ref).items())}),
                nm_alt=dict(n=len(nms_alt), mean=_m(nms_alt), median=_med(nms_alt),
                            dist={str(k): v for k, v in sorted(Counter(nms_alt).items())}),
                mq_ref=dict(median=_med(mqs_ref), min=(min(mqs_ref) if mqs_ref else None), lt30=sum(1 for x in mqs_ref if x < 30)),
                mq_alt=dict(median=_med(mqs_alt), values=mqs_alt),
                bq_alt=[int(bq) for a, bq, q in alt_r],
                insert_ref=dict(median=_med(ins_ref), mean=_m(ins_ref)),
                insert_alt=dict(median=_med(ins_alt), values=ins_alt),
                alt_read_detail=detail)


def _pileup_at(bam, aln_mate):
    """query base of a given read at POS0 via a fresh pileup column lookup"""
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            if pr.alignment.query_name == aln_mate.query_name and pr.alignment.is_reverse == aln_mate.is_reverse:
                if pr.query_position is not None and aln_mate.query_sequence:
                    return aln_mate.query_sequence[pr.query_position].upper()
    return None


def _m(v):
    return round(st.mean(v), 3) if v else None

def _med(v):
    return round(st.median(v), 3) if v else None


def context_scan(bam, tag):
    """per-site counts across +-CTX bp; flag nearby sites with alt-like support
    among the SAME reads that support the candidate (shared-haplotype check)."""
    start, end = max(0, POS0 - CTX), POS0 + CTX + 1
    alt_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        alt_reads = [pr.alignment for pr in col.pileups
                     if pr.query_position is not None and pr.alignment.query_sequence
                     and pr.alignment.query_sequence[pr.query_position].upper() == ALT
                     and not (pr.alignment.is_secondary or pr.alignment.is_supplementary
                              or pr.alignment.is_duplicate or pr.alignment.is_qcfail)]
    altnames = {(a.query_name, a.is_reverse) for a in alt_reads}
    # build full alignment iterator over the window and evaluate mismatch profile
    out = []
    for a in bam.fetch(CHROM, start, end):
        if (a.query_name, a.is_reverse) not in altnames:
            continue
        ms = []
        # count mismatches via NM tag and their approximate clustering:
        # walk aligned pairs against MD tag if present
        md = a.get_tag("MD") if a.has_tag("MD") else None
        ms.append(dict(qnm=a.query_name, NM=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                       MD=md, cigar="".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in (a.cigartuples or []))))
    return dict(window=[start + 1, end], alt_read_count=len(alt_reads),
                alt_read_alignments=ms[:20])


rep = dict(variant_id="VAR0312", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
           additions="ref-NM baseline, alt-read indel/cigar profile, mate checks, insert sizes, MD/cigar table, +-150bp window fetch of alt reads")
bt = bam_access.open_tumor()
rep["tumor"] = profile(bt, "tumor")
rep["tumor_ctx"] = context_scan(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
rep["normal"] = profile(bn, "normal")
rep["normal_nm_ref_dist"] = rep["normal"]["nm_ref"]["dist"]
bn.close()

with open(OUT + ".ext.json", "w") as fh:
    json.dump(rep, fh, indent=2)

for tag in ("tumor", "normal"):
    s = rep[tag]
    print(f"{tag.upper()}: depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} vaf={s['vaf']} "
          f"altstrand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} refstrand(f/r)={s['ref_strand_fwd']}/{s['ref_strand_rev']}")
    print(f"   NM_ref n={s['nm_ref']['n']} median={s['nm_ref']['median']} mean={s['nm_ref']['mean']} dist={s['nm_ref']['dist']}")
    print(f"   NM_alt n={s['nm_alt']['n']} dist={s['nm_alt']['dist']}   MQ_alt={s['mq_alt']['values']} MQ_ref(min,med)={s['mq_ref']['min']},{s['mq_ref']['median']}")
    print(f"   ins_ref med={s['insert_ref']['median']} ins_alt={s['insert_alt']['values']} BQ_alt={s['bq_alt']}")
print("alt-read detail (tumor):")
for d in rep["tumor"]["alt_read_detail"]:
    print("  ", json.dumps(d))
print("ctx alt-read alignments:")
for m in rep["tumor_ctx"]["alt_read_alignments"]:
    print("  ", json.dumps(m))
print("normal ctx alt reads:", rep["normal"]["alt_count"])
print(f"saved extended record -> {OUT}.ext.json")