#!/usr/bin/env python
"""VAR0197 modified extractor: adds per-read mismatch-position detail and nearby
indel/skip context for the alt-supporting reads, to test for systematic
misalignment (repetitive/paralog signal) vs. a clean variant pileup.
Changes vs. shared script: extra extended block; core features unchanged.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 134617418, "G", "T"
pos0 = POS1 - 1
FLANK = 60  # window +/- 60 bp to inspect read alignment content


def cigar_mismatch_profile(aln, ref_iter):
    """Walk aligned pairs; return list of (refpos, querybase, bq, is_del_or_skip)."""
    out = []
    refseq = ref_iter  # dict refpos -> base
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return out
    for qpos, rpos, rb in pairs:
        if rpos is None:
            continue
        if not aln.reference_start <= rpos < aln.reference_end:
            pass
        in_win = (pos0 - FLANK) <= rpos <= (pos0 + FLANK)
        if qpos is None:
            if in_win:
                out.append(dict(refpos=rpos + 1, type="del_or_skip", bq=None))
            continue
        qb = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        if in_win:
            if rb is not None:
                if qb != rb.upper():
                    out.append(dict(refpos=rpos + 1, type="mismatch", base=qb, bq=bq))
            else:
                out.append(dict(refpos=rpos + 1, type="insert_or_x", base=qb, bq=bq))
    return out


def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            if pr.query_position is not None:
                reads.append(pr.alignment)
    return reads


def analyze(bam):
    alns = collect(bam)
    alt_rows, ref_mismatch_tot, alt_mismatch_tot = [], [], []
    for aln in alns:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qpos_ = None
        for pr in aln.get_aligned_pairs():
            pass
        # find query pos at variant by walking aligned pairs again via pileup trick:
        # simpler: use aln.get_aligned_pairs and locate refpos == pos0
        vp = None
        for q, r, seq in aln.get_aligned_pairs(with_seq=True):
            if r == pos0:
                vp = q
                break
        if vp is None:
            continue
        qb = aln.query_sequence[vp].upper() if aln.query_sequence else None
        bq = int(aln.query_qualities[vp]) if aln.query_qualities else None
        prof = cigar_mismatch_profile(aln, None)
        row = dict(kind=("alt" if qb == ALT else "ref"), strand=("-" if aln.is_reverse else "+"),
                   bq=bq, mapq=int(aln.mapping_quality),
                   end_dist=min(vp, (aln.query_length or 0) - 1 - vp),
                   ref_start=int(aln.reference_start), read_len=aln.query_length,
                   variant_event=prof, )
        if row["kind"] == "alt":
            alt_rows.append(row)
        # mismatch count inside window (excluding the variant itself)
        extra = [e for e in prof if not (abs(e["refpos"] - POS1) < 5)]
        (alt_mismatch_tot if row["kind"] == "alt" else ref_mismatch_tot).extend(extra)
    # reference bases around the locus from one long read (for local context)
    context = None
    for aln in alns:
        if aln.reference_start <= pos0 - 10 and (aln.reference_end or 0) >= pos0 + 10:
            rpos0 = aln.reference_start
            seq = aln.query_sequence
            # rebuild ref sequence from aligned pairs is not direct; skip precise ref
            context = dict(read_span=(aln.reference_start, aln.reference_end))
            break
    mism_alt = sorted(e["refpos"] for e in alt_mismatch_tot)
    mism_ref = sorted(e["refpos"] for e in ref_mismatch_tot)
    return alt_rows, dict(
        alt_rows=len(alt_rows),
        alt_extra_mismatch_positions=mism_alt,
        ref_extra_mismatch_positions=mism_ref,
        alt_extra_mismatch_n=len(mism_alt),
        ref_extra_mismatch_n=len(mism_ref),
    )


def main():
    bt = bam_access.open_tumor()
    alt_rows_t, ext_t = analyze(bt)
    # per-read summary
    per = [dict(strand=r["strand"], bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
                read_len=r["read_len"], ref_start=r["ref_start"],
                events=r["variant_event"]) for r in alt_rows_t]
    per.sort(key=lambda r: (-r["end_dist"]))
    print(json.dumps(dict(tumor_extended=ext_t, per_alt_read=per), indent=1))
    bt.close()


if __name__ == "__main__":
    main()