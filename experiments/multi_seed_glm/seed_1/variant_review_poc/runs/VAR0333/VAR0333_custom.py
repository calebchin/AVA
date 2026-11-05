#!/usr/bin/env python
"""VAR0333 custom deep-dive features (modified copy logic; second-stage analysis).

Extra features beyond the shared extractor:
  1. ref-read NM baseline (tumor + normal) to contextualize alt-read NM.
  2. Per-alt-read mismatch profile: positions/bases/BQ of all mismatches vs ref
     genome relative to the alt base -> shared-foreign-haplotype signature.
  3. Mate-read check: what does the mate of each alt-supporting fragment show at
     the locus (real heterozygous alt should appear on the overlapping mate too).
  4. Reverse-strand read base distribution at the locus (is G->T error seen on
     reads that came off the flowcell the other way?).
  5. Flanking +/-10bp per-base non-reference counts (error context).
Bases compared against the reference from the bam reference? bam_access gives
alignments only, so mismatches are computed via reference from MD tag if present,
else via pysam get_reference_sequence if available.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 84553147, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0333/custom_features.json"


def ref_base_at(bam, chrom, pos0):
    seq = None
    try:
        if bam.has_reference():
            seq = bam.get_reference_sequence(chrom, pos0, pos0 + 1)
    except Exception:
        seq = None
    return seq.upper() if seq else None


def mismatch_profile(aln, refseq_full, qpos_at_locus):
    """Return list of (offset_from_locus_qpos, refbase, readbase, bq) for
    mismatches within +/-25bp of the locus query position, using MD tag or
    reference sequence if reachable."""
    out = []
    try:
        fs = aln.get_aligned_pairs(matches_only=True)
        refstart = aln.reference_start
        for rp, qp in fs:
            if qp is None or rp is None:
                continue
            d = qp - qpos_at_locus
            if abs(d) > 25:
                continue
            if 0 <= rp - refstart < len(refseq_full):
                rb = refseq_full[rp - refstart].upper()
            else:
                rb = None
            readb = aln.query_sequence[qp].upper()
            bq = aln.query_qualities[qp] if aln.query_qualities is not None else None
            if rb is not None:
                # insertion context -> skip indel handling; only direct mismatch
                if readb != rb:
                    out.append(dict(off=int(d), ref=rb, base=readb, bq=int(bq) if bq is not None else None))
    except Exception as e:
        return out  # empty; MD fallback not needed for judgement
    return out


def analyze(sample, opener):
    bam = opener()
    refseq_full = None
    try:
        if bam.has_reference():
            refseq_full = bam.get_reference_sequence(CHROM, POS0 - 300, POS0 + 300).upper()
    except Exception:
        refseq_full = None

    col_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            col_reads.append((aln, qpos, base, bq))

    ref_nms = [int(a.get_tag("NM")) for a, _, b, _ in col_reads
               if b == REF and not a.is_secondary and not a.is_supplementary and not a.is_duplicate and b is not None]
    alt_sel = [(a, qpos, bq) for a, qpos, b, bq in col_reads
               if b == ALT and not a.is_secondary and not a.is_supplementary and not a.is_duplicate]
    rev_bases = {}
    for a, _, b, bq in col_reads:
        if a.is_reverse and not a.is_secondary and not a.is_supplementary:
            rev_bases[b] = rev_bases.get(b, 0) + 1
    fwd_bases = {}
    for a, _, b, bq in col_reads:
        if not a.is_reverse and not a.is_secondary and not a.is_supplementary:
            fwd_bases[b] = fwd_bases.get(b, 0) + 1

    alt_detail = []
    for a, qpos, bq in alt_sel:
        aln = a
        mm = mismatch_profile(aln, refseq_full, qpos) if refseq_full else []
        # mate check: fetch mate and look at locus
        mate_info = None
        try:
            if aln.is_paired:
                m = bam.mate(aln)
                # recompute mate's base at locus
                mb = mq = None
                if m.reference_start is not None:
                    # use get_aligned_pairs to find locus
                    for rp, qp in m.get_aligned_pairs(matches_only=True):
                        if rp == POS0:
                            mb = m.query_sequence[qp].upper()
                            mq = int(m.query_qualities[qp]) if m.query_qualities is not None else None
                            break
                mate_info = dict(mate_name=m.query_name, mate_rev=m.is_reverse,
                                 mate_qname_strand=("+" if not m.is_reverse else "-"),
                                 mate_base_at_locus=mb, mate_bq=mq,
                                 mate_mapq=int(m.mapping_quality))
        except Exception as e:
            mate_info = dict(error=str(e))
        alt_detail.append(dict(
            qname=aln.query_name,
            is_rev=aln.is_reverse,
            bq=bq,
            mapq=int(aln.mapping_quality),
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            read_start=int(aln.reference_start),
            end_dist=min(qpos, (aln.query_length or len(aln.query_sequence)) - 1 - qpos),
            mismatches_near=mm,
            mate=mate_info,
        ))

    # flanking non-ref counts at +/-10 bp
    flank = []
    lo, hi = POS0 - 10, POS0 + 11
    for p in range(lo, hi):
        counts = {}
        try:
            for c2 in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                 max_depth=1_000_000, min_base_quality=0):
                if c2.reference_pos != p:
                    continue
                for pr in c2.pileups:
                    if pr.alignment.is_secondary or pr.alignment.is_supp or pr.alignment.is_duplicate:
                        continue
                    if pr.query_position is None or not pr.alignment.query_sequence:
                        continue
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    counts[b] = counts.get(b, 0) + 1
        except Exception:
            counts = {}
        flank.append({"pos1": p + 1, "counts": counts})

    res = dict(sample=sample,
               ref_nm_median=st.median(ref_nms) if ref_nms else None,
               ref_nm_mean=round(st.mean(ref_nms), 2) if ref_nms else None,
               ref_n_nm=len(ref_nms),
               ref_nm_hist={str(k): ref_nms.count(k) for k in sorted(set(ref_nms))},
               fwd_base_counts=fwd_bases,
               rev_base_counts=rev_bases,
               alt_detail=alt_detail,
               flank_counts=flank)
    bam.close()
    return res


out = dict(tumor=analyze("tumor", bam_access.open_tumor),
           normal=analyze("normal", bam_access.open_normal))
with open(OUT, "w") as f:
    json.dump(out, f, indent=1, default=str)
print("wrote", OUT)