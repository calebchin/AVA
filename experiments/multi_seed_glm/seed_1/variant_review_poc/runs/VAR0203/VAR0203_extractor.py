#!/usr/bin/env python
"""Modified probe for VAR0203 (copy of extract_pileup_features.py, extended).

Changes vs. shared script (which was run unmodified to produce evidence.json):
  1. Also profiles REF reads' NM (tag) distribution per sample, to contextualize
     the alt reads' NM values.
  2. For each alt read: full CIGAR, read length, variant read position (0-based
     and fraction), alignment start/end, mate coords, insert size, and the exact
     positions of ALL mismatches vs the reference (fetched over a +/- 60bp window),
     to see whether mismatches cluster near the variant base or read ends.
  3. Consensus sequence context +/- 10 bp around the locus from the pileup
     (homopolymer / run context check).
  4. Scans the normal for ANY non-ref base in a +/- 60 bp window (background
     error rate estimate), and tumor likewise.
Writes its own output file; does not touch the shared script.
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 127384987, "G", "T"
POS0 = POS1 - 1
WIN = 60


def fetch_ref_seq(bam):
    """Consensus of ref-supporting primary reads per column in window."""
    refseq = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=500, min_base_quality=0):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            refseq[col.reference_pos] = max(counts, key=counts.get)
    return refseq


def mismatch_profile(bam, refseq):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if base != ALT:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            # all mismatches vs consensus ref within overlapping region
            mm = []
            for p in range(max(POS0 - WIN, aln.reference_start), min(POS0 + WIN + 1, aln.reference_end or POS0 + WIN + 1)):
                qr = aln.get_reference_positions(full_length=False)
                # map ref pos -> query pos
            refpos2q = {rp: q for q, rp in enumerate(aln.get_reference_positions(full_length=False))}
            for rp, q in refpos2q.items():
                rb = refseq.get(rp)
                if rb is None:
                    continue
                qb = aln.query_sequence[q].upper()
                if qb != rb:
                    mm.append((rp - POS0, qb, rb, aln.query_qualities[q] if aln.query_qualities else None))
            out.append(dict(
                strand=("-" if aln.is_reverse else "+"),
                base=base,
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                mapq=int(aln.mapping_quality),
                cigar=aln.cigarstring,
                read_len=qlen,
                qpos_of_alt=qpos,
                qpos_frac=round(qpos / max(qlen - 1, 1), 3),
                end_dist=min(qpos, qlen - 1 - qpos),
                ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end) if aln.reference_end else None,
                mate_ref_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                insert_size=int(aln.template_length),
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                mismatches=sorted(mm),
                name=aln.query_name,
            ))
    return out


def ref_nm_dist(bam):
    nms, at_site = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() == REF and aln.has_tag("NM"):
                nms.append(int(aln.get_tag("NM")))
    return dict(n=len(nms), median=st.median(nms) if nms else None,
                mean=round(st.mean(nms), 2) if nms else None,
                min=min(nms) if nms else None, max=max(nms) if nms else None)


def window_error_rate(bam):
    """Fraction of non-consensus bases in window (primary reads only), and total."""
    tot, err = 0, 0
    err_at_var = {"n": 0}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=500, min_base_quality=0):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if not counts:
            continue
        cons = max(counts, key=counts.get)
        for b, c in counts.items():
            tot += c
            if b != cons:
                err += c
                if col.reference_pos == POS0 and b == ALT:
                    err_at_var["n"] += c
    return dict(window_total_bases=tot, window_nonconsensus_bases=err,
                window_error_rate=round(err / tot, 4) if tot else None,
                alt_reads_in_window=err_at_var["n"])


def context_string(refseq):
    return "".join(refseq.get(p, "?") for p in range(POS0 - 10, POS0 + 11))


report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    refseq = fetch_ref_seq(bam)
    report[tag] = dict(
        context_10bp=context_string(refseq),
        alt_reads_detail=mismatch_profile(bam, refseq),
        ref_nm=ref_nm_dist(bam),
        window_errors=window_error_rate(bam),
    )
    bam.close()

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0203/VAR0203_probe.json"
with open(out, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))