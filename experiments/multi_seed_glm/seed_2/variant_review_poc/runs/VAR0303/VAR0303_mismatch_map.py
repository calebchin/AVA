#!/usr/bin/env python
"""Scratch view for VAR0303: per-read mismatch positions within +/-20bp of the
candidate locus, using the depth-80+ pileup MODAL base as the local reference
(derived purely from the reads; no external reference/annotation used).
Purpose: are the alt reads' extra mismatches co-ordinated (shared positions ->
divergent/cross-mapped source) or random per-read noise?"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 149979189, "G", "C"
POS0 = POS1 - 1
FLANK = 20

def modal_seq(bam):
    seq = {}
    for p in range(POS0 - FLANK, POS0 + FLANK + 1):
        counts = collections.Counter()
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                counts[aln.query_sequence[qpos].upper()] += 1
        seq[p] = counts.most_common(1)[0][0] if counts else None
    return seq

def mism_profile(bam, modal):
    profiles = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            kind = "ALT" if base == ALT else ("REF" if base == REF else "OTH")
            # query offset -> reference position map within window
            mism = []
            for qp, rp in aln.get_aligned_pairs():
                if rp is None or qp is None or aln.query_sequence is None:
                    continue
                if abs(rp - POS0) > FLANK:
                    continue
                q = aln.query_sequence[qp].upper()
                m = modal.get(rp)
                if m and q != m:
                    mism.append(rp - POS0)
            profiles.append(dict(kind=kind, strand=("-" if aln.is_reverse else "+"),
                                 mapq=int(aln.mapping_quality),
                                 is_rev=aln.is_reverse,
                                 fragment=int(aln.reference_start),
                                 mism_window=sorted(mism)))
    return profiles

for tag in ("tumor", "normal"):
    bam = (bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal())
    modal = modal_seq(bam)
    profiles = mism_profile(bam, modal)
    bam.close()
    pos = POS1
    locus = min(p for p in modal if abs(p - pos) <= FLANK)
    seqstr = "".join(modal[p] for p in sorted(modal))
    print(f"== {tag} == window ref (modal, {locus+1}..): {seqstr}")
    alt_p = [x for x in profiles if x["kind"] == "ALT"]
    ref_p = [x for x in profiles if x["kind"] == "REF"]
    for x in alt_p:
        print("ALT ", x["strand"], "MQ", x["mapq"], "frag", x["fragment"], "mism", x["mism_window"])
    cnt = collections.Counter()
    for x in ref_p:
        for m in x["mism_window"]:
            cnt[m] += 1
    print(f"REF-read mismatch counts per window offset (n_ref={len(ref_p)}):",
          dict(sorted(cnt.items())))
    # co-ordination test: mismatches (offset != 0) shared by >=2 alt reads
    alt_cnt = collections.Counter()
    for x in alt_p:
        for m in x["mism_window"]:
            if m != 0:
                alt_cnt[m] += 1
    print("ALT-read non-candidate mismatch offsets shared across alt reads:",
          dict(sorted(alt_cnt.items())))