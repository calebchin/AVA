#!/usr/bin/env python
"""VAR0166 custom extractor copy -- additional read-level features.

Base: scripts/extract_pileup_features.py. Additive changes (shared file untouched):
  1. Per ALT read: query length, CIGAR, bp-from-end, fraction along read, complete
     mismatch list (ref pos / read base / base quality / bp from read end /
     distance from the variant), and the +/-5bp read context around the variant.
  2. Mismatch-burden histogram for REF reads as a baseline.
  3. Window scan +/-8bp: non-consensus base counts split by strand.
  4. The NORMAL non-ref read(s): base / BQ / MQ / strand.
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 242028396, "T", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0166/custom_extra.json"
W = 8


def col_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            out.append(pr)
    return out


def misread(aln, qlen):
    """Mismatches via get_aligned_pairs(with_seq=True); ref base orientation
    verified against the read's strand."""
    dets = []
    n = 0
    for rp, qp2, rb in aln.get_aligned_pairs(with_seq=True):
        if qp2 is None or rp is None or rb is None:
            continue
        if aln.is_reverse:
            rb = rb.upper()
        else:
            rb = rb.upper()
        if qp2 >= len(aln.query_sequence):
            continue
        qb = aln.query_sequence[qp2].upper()
        if qb != rb:
            n += 1
            dets.append(dict(refpos=rp, ref_base=rb, qbase=qb,
                             bq=(int(aln.query_qualities[qp2]) if aln.query_qualities else None),
                             bp_from_end=min(qp2, qlen - 1 - qp2),
                             from_variant=rp - POS0))
    return n, dets


bt = bam_access.open_tumor()
prs = col_reads(bt)
alts, refs = [], []
for pr in prs:
    b = pr.alignment.query_sequence[pr.query_position].upper()
    (alts if b == ALT else refs).append(pr)

alt_detail = []
for pr in alts:
    aln = pr.alignment
    qp = pr.query_position
    qlen = aln.query_length or len(aln.query_sequence)
    nmm, dets = misread(aln, qlen)
    alt_detail.append(dict(
        rev=aln.is_reverse, cigar=aln.cigarstring, qlen=qlen, qpos=qp,
        bp_from_end=min(qp, qlen - 1 - qp), start=aln.reference_start,
        frac_pos=round(qp / (qlen - 1), 3),
        bq=int(aln.query_qualities[qp]) if aln.query_qualities else None,
        mapq=aln.mapping_quality,
        nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
        n_mismatch_this_pass=nmm,
        ctx=aln.query_sequence[max(0, qp - 5):qp + 6],
        mismatches=dets))

ref_mism_hist = collections.Counter()
for pr in refs:
    aln = pr.alignment
    qlen = aln.query_length or len(aln.query_sequence)
    nmm, _ = misread(aln, qlen)
    ref_mism_hist[nmm] += 1

win = {}
for col in bt.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p0 = col.reference_pos
    c = collections.Counter()
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None:
            continue
        b = aln.query_sequence[pr.query_position].upper()
        s = "REV" if aln.is_reverse else "FWD"
        if b == REF:
            key = "REF"
        elif p0 == POS0 and b == ALT:
            key = "ALT"
        else:
            key = f"other_{b}"
        c[f"{key}_{s}"] += 1
    win[p0 + 1] = dict(c)
bt.close()

bn = bam_access.open_normal()
nother = []
for pr in col_reads(bn):
    aln = pr.alignment
    b = aln.query_sequence[pr.query_position].upper()
    if b != REF:
        nother.append(dict(base=b, bq=int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None,
                           mapq=aln.mapping_quality, rev=aln.is_reverse, cigar=aln.cigarstring, qlen=aln.query_length))
bn.close()

out = dict(alt_detail=alt_detail, ref_mismatch_hist=dict(ref_mism_hist),
           ref_n=len(refs), window=dict((str(k), v) for k, v in win.items()),
           normal_nonref=nother)
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))