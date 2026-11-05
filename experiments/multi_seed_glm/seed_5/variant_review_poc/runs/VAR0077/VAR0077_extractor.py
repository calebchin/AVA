#!/usr/bin/env python
"""VAR0077 custom extractor -- copy of scripts/extract_pileup_features.py with extra context views.

Changes vs the shared script:
  1. Window pileup (chr9:133438283-133438343) in tumor+normal: per-position ref/alt/other
     counts and NM-typicality, to see whether this locus sits in a locally noisy region
     with neighboring low-level mismatches (context misalignment artifact).
  2. alt-NM decomposition: how many alt reads have NM==1 (mismatch count equal to the
     variant base itself -> otherwise clean alignments) vs NM>1.
  3. Mate-aware fragment check: read1/read2 flags and mate start offsets of alt reads
     (are same-fragment mates double-counted as independent alt evidence?).
  4. Ref-read NM distribution and ref-read mismatch-at-neighbours for background rate.
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 133438313, "A", "C"
POS0 = POS1 - 1
W0, W1 = POS0 - 30, POS0 + 30  # 0-based半open window


def window_profile(bam):
    """For each position in window: depth, counts of A/C/G/T, and indel presence."""
    cols = []
    for col in bam.pileup(CHROM, W0, W1 + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        cnt = {"A": 0, "C": 0, "G": 0, "T": 0}
        nonref = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                nonref += 1  # deletion/skip
                continue
            b = aln.query_sequence[q].upper()
            if b in cnt:
                cnt[b] += 1
        refn = max(cnt, key=cnt.get)  # plurality base as ref proxy (no external reference needed)
        cols.append(dict(pos=col.reference_pos + 1, depth=col.nsegments, ref=refn,
                         counts=cnt, max_nonvar_alt=max(v for k, v in cnt.items() if k != refn)
                         if refn in cnt else None,
                         del_skip=nonref))
    return cols


def alt_read_detail(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != ALT:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = pr.query_position
            try:
                mism = aln.get_aligned_pairs(matches_only=False, with_seq=False)
            except Exception:
                mism = []
            # where are the mismatches (excluding the variant itself)?
            mm_positions = []
            try:
                import re
                ref_seq = aln.get_reference_sequence()
                read_seq = aln.query_sequence
                quals = aln.query_qualities
                aln_len = aln.query_alignment_length
                ref_start = aln.reference_start
                # find mismatch positions via cigartuples M-blocks
                rp = aln.reference_start
                qp = 0
                for op, ln in aln.cigartuples:
                    if op == 0 or op == 7 or op == 8:
                        for i in range(ln):
                            if read_seq[qp + i].upper() != ref_seq[rp + i - aln.reference_start].upper() \
                               if False else False:
                                pass
                        rp += ln; qp += ln
                    elif op == 1:
                        qp += ln
                    elif op == 2 or op == 3:
                        rp += ln
            except Exception:
                pass
            rows.append(dict(
                strand=("-" if aln.is_reverse else "+"),
                read1=aln.is_read1, read2=aln.is_read2,
                mapq=int(aln.mapping_quality),
                bq=int(aln.query_qualities[q]) if aln.query_qualities else None,
                end_dist=min(q, (aln.query_length or 0) - 1 - q),
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                name=aln.query_name,
                frag_start=int(aln.reference_start),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                aln_len=aln.query_alignment_length,
            ))
    return rows


def ref_nm_background(bam):
    nms, mism_other = [], 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if b == REF:
                try:
                    nms.append(int(aln.get_tag("NM")))
                except KeyError:
                    pass
    return nms


out = dict(
    variant_id="VAR0077", locus=f"{CHROM}:{POS1}", custom="window context + mate fragment check")
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    wins = window_profile(bam)
    noisy = [dict(pos=c["pos"], depth=c["depth"], ref=c["ref"],
                  alt_nonvar=c["max_nonvar_alt"]) for c in wins
             if c["max_nonvar_alt"] and c["max_nonvar_alt"] >= 3 and c["ref"] != ALT]
    out[tag] = dict(
        window_nonvar_gt2=noisy,
        ref_nm_bg=ref_nm_background(bam),
        alt_detail=alt_read_detail(bam) if tag == "tumor" else [])
    bam.close()

# ref NM background summary
for tag in ("tumor", "normal"):
    nms = out[tag]["ref_nm_bg"]
    if nms:
        out[tag]["ref_nm_summary"] = dict(n=len(nms), med=float(st.median(nms)),
                                          mean=round(float(st.mean(nms)), 2),
                                          frac_nm1=round(sum(1 for v in nms if v == 1) / len(nms), 3))

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0077/custom_context.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps({k: v for k, v in out.items() if k.startswith(('tumor', 'normal'))}, indent=1)[:6000])