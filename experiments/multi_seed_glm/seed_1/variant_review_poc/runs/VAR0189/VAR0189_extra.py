#!/usr/bin/env python
"""Custom additional features for VAR0189 (my modified copy of the extractor).
Adds: NM distribution of REF reads (tumor+normal), per-alt-read mismatch positions,
indel/CIGAR context near the locus, read-position spread of the alt base, and a
wider-bin check for other bases in the pileup."""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 10259769, "C", "T"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            qlen = a.query_length or len(a.query_sequence)
            out.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                            rev=a.is_reverse, qpos=qpos, qlen=qlen,
                            nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                            cig=a.cigartuples, start=int(a.reference_start),
                            name=a.query_name))
    return out

def mismatch_positions(a, qpos):
    """Genomic positions (besides the variant itself) where the read disagrees
    with the reference within its aligned span."""
    seq = a.query_sequence
    quals = a.query_qualities
    refseq = a.get_reference_sequence().upper()
    bad = []
    for q, r in a.get_aligned_pairs(matches_only=True):
        if r is None or q is None:
            continue
        rq = seq[q].upper()
        rr = refseq[r - a.reference_start].upper()
        if rq != rr:
            bqv = int(quals[q]) if quals is not None else None
            bad.append(dict(gp=r + 1, ref=rr, read=rq, bq=bqv,
                            is_variant_site=(r + 1 == POS1)))
    return bad

report = {"tumor": {}, "normal": {}}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam)
    ref_reads = [r for r in reads if r["base"] == REF]
    alt_reads = [r for r in reads if r["base"] == ALT]
    oth = [r for r in reads if r["base"] not in (REF, ALT)]
    nms_ref = [r["nm"] for r in ref_reads if r["nm"] is not None]
    nms_alt = [r["nm"] for r in alt_reads if r["nm"] is not None]
    # read-position spread of the alt base (fraction along the read)
    fracs = [r["qpos"] / max(r["qlen"] - 1, 1) for r in alt_reads]
    # indels within +/-10 bp in alt reads
    indels = 0
    for r in alt_reads:
        for op, ln in (r["cig"] or []):
            if op in (1, 2):
                indels += 1
    # mismatch detail on alt reads (other mismatched sites + their base qualities)
    mm_detail = []
    bam.reset()
    for r in alt_reads:
        pass
    # need actual AlignmentFile objects for get_reference_sequence; redo scan
    alts_detail = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if any([a.is_secondary, a.is_supplementary, a.is_duplicate, a.is_qcfail]):
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if a.query_sequence[qpos].upper() != ALT:
                continue
            mm = mismatch_positions(a, qpos)
            others = [m for m in mm if not m["is_variant_site"]]
            alts_detail.append(dict(start=int(a.reference_start), rev=a.is_reverse,
                                    n_other_mm=len(others), other_mm=others))
    bam.reset()
    # same for a sample of ref reads
    refs_detail = []
    cnt = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if any([a.is_secondary, a.is_supplementary, a.is_duplicate, a.is_qcfail]):
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if a.query_sequence[qpos].upper() != REF:
                continue
            mm = mismatch_positions(a, qpos)
            others = [m for m in mm if not m["is_variant_site"]]
            refs_detail.append(dict(start=int(a.reference_start), rev=a.is_reverse,
                                    n_other_mm=len(others)))
            cnt += 1
    report[label] = dict(
        n_primary=len(reads), n_ref=len(ref_reads), n_alt=len(alt_reads), n_other=len(oth),
        other_bases=sorted(set(r["base"] for r in oth)),
        ref_nm=dict(n=len(nms_ref), mean=round(st.mean(nms_ref), 2) if nms_ref else None,
                    median=st.median(nms_ref) if nms_ref else None,
                    frac_ge2=round(sum(1 for x in nms_ref if x >= 2) / len(nms_ref), 3) if nms_ref else None,
                    frac_ge3=round(sum(1 for x in nms_ref if x >= 3) / len(nms_ref), 3) if nms_ref else None,
                    max=max(nms_ref) if nms_ref else None),
        alt_nm=dict(n=len(nms_alt), mean=round(st.mean(nms_alt), 2) if nms_alt else None,
                    median=st.median(nms_alt) if nms_alt else None, max=max(nms_alt) if nms_alt else None),
        alt_pos_frac=dict(min=round(min(fracs), 3) if fracs else None,
                          max=round(max(fracs), 3) if fracs else None,
                          in_middle_10_90=round(sum(1 for f in fracs if 0.1 <= f <= 0.9) / len(fracs), 3) if fracs else None),
        alt_reads_with_indel_cigar=indels,
        alt_other_mm_detail=alts_detail,
        ref_other_mm_summary=dict(n=len(refs_detail),
            mean_other_mm=round(st.mean([d["n_other_mm"] for d in refs_detail]), 2) if refs_detail else None,
            frac_with_ge1=round(sum(1 for d in refs_detail if d["n_other_mm"] >= 1) / len(refs_detail), 3) if refs_detail else None),
    )
    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json"), "w") as f:
    json.dump(report, f, indent=1, default=str)
print(json.dumps(report, indent=1, default=str))