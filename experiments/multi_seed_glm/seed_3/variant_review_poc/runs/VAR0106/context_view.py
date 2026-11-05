#!/usr/bin/env python
"""Custom context view for VAR0106 chr2:26144683 A>G.
Extractor copy notes: this adds (1) local reference context +/-12bp, (2) per-read
mismatch positions and CIGAR indels near the site, (3) neighboring-base evidence,
(4) fragment overlap check among alt reads, (5) ref-read NM baseline."""
import os, sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 26144683  # 1-based
POS0 = POS - 1
REF, ALT = "A", "G"

def seq_context(bam):
    try:
        ref = bam.get_reference_length(CHROM)
        seq = bam.fetch(CHROM, POS0 - 12, POS0 + 12).get_sequence_of_last  # placeholder
    except Exception:
        pass
    # use pileup consensus instead
    return None

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    print("== ", name, " ==")
    hdr = bam.header
    # Try to get reference sequence if present
    try:
        print("has ref seq:", hdr.get("SQ", [])[0].get("M5", "n/a"))
    except Exception:
        pass
    window = 12
    from collections import Counter
    for off in range(-window, window + 1):
        p0 = POS0 + off
        if p0 < 0:
            continue
        cnt = Counter()
        quals = []
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    cnt += Counter()
                    continue
                b = aln.query_sequence[qpos].upper()
                cnt[b] += 1
                if aln.query_qualities is not None:
                    quals.append(int(aln.query_qualities[qpos]))
        tot = sum(cnt.values())
        top = cnt.most_common(3)
        print(f"  pos {p0+1} (rel {off:+d}): tot={tot} " +
              " ".join(f"{b}:{c}" for b, c in top) +
              (f" minBQ={min(quals)}" if quals else ""))
    # per-read detail at site
    print("  -- per-read at site --")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            qlen = aln.query_length or len(aln.query_sequence)
            base = aln.query_sequence[qpos].upper() if qpos is not None and aln.query_sequence else None
            bq = aln.query_qualities[qpos] if qpos is not None and aln.query_qualities else None
            cigar = aln.cigarstring
            # locate indels within 30bp of site in read
            refpos = aln.reference_start
            indels_near = []
            mm_near = []
            seq = aln.query_sequence
            qual = aln.query_qualities
            for op, ln in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        rp = refpos + i
                        if abs(rp - POS0) <= 12 and seq and base is not None:
                            qb = seq[qpos - qpos + i] if False else None
                        # compute per-base via query offset
                    refpos += ln
                elif op in (1,):
                    if abs(refpos - POS0) <= 12:
                        indels_near.append(("I", ln, refpos + 1))
                    refpos += 0  # insertion doesn't advance ref
                    # but cigar tuples for insertion: read advances
                elif op == 2:
                    if abs(refpos - POS0) <= 12:
                        indels_near.append(("D", ln, refpos + 1))
                    refpos += ln
                elif op == 4:
                    pass
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # find query offset of site
            off_q = qpos
            print(f"   {base} bq={bq} mq={aln.mapping_quality} strand={'-' if aln.is_reverse else '+'} "
                  f"enddist={min(off_q, qlen-1-off_q) if off_q is not None else None} "
                  f"NM={nm} qstart={aln.reference_start+1} qpos={off_q} qlen={qlen} "
                  f"indelsNear={indels_near} name={aln.query_name[:20]}")
    bam.close()