#!/usr/bin/env python
"""Custom read-level view for VAR0214 chr7:147250336 A>T (my copy; not a shared script)."""
import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 147250336, "A", "T"
POS0 = POS1 - 1

def mismatches(aln):
    """List mismatch positions (ref coord) and the query base there, from aligned pairs."""
    out = []
    if aln.query_sequence is None or aln.cigartuples is None:
        return out
    refpos = aln.reference_start
    qpos = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(l):
                rb = aln.get_reference_sequence()  # not available per-read; use md? fallback below
                out.append((refpos + i, qpos + i))
            refpos += l; qpos += l
        elif op == 1:
            qpos += l
        elif op in (2, 3):
            refpos += l
        elif op == 4:
            qpos += l
    return out

def read_detail(aln, qpos_at_site):
    """Collect other-mismatch info for one read using pileup over its span."""
    details = []
    if aln.query_sequence is None or aln.cigartuples is None or aln.query_qualities is None:
        return details
    refpos = aln.reference_start
    qidx = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for i in range(l):
                details.append((refpos + i, qidx, aln.query_sequence[qidx].upper(),
                                int(aln.query_qualities[qidx])))
                qidx += 1
            refpos += l
        elif op == 1:
            qidx += l
        elif op in (2, 3):
            refpos += l
        elif op == 4:
            qidx += l
    return details

def sample_profile(bam, label):
    # Gather reads overlapping the site
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr)
    # Identify alt reads
    alt_reads, ref_reads = [], []
    for pr in reads:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qp = pr.query_position
        if qp is None:
            continue
        base = aln.query_sequence[qp].upper()
        if base == ALT:
            alt_reads.append(pr)
        elif base == REF:
            ref_reads.append(pr)

    print(f"== {label}: {len(alt_reads)} alt reads, {len(ref_reads)} ref reads ==")

    # NM distribution of ref reads
    nms_ref = []
    for pr in ref_reads:
        try:
            nms_ref.append(int(pr.alignment.get_tag("NM")))
        except KeyError:
            pass
    if nms_ref:
        print(f"ref NM: median={st.median(nms_ref)} mean={st.mean(nms_ref):.2f} "
              f"min={min(nms_ref)} max={max(nms_ref)} n={len(nms_ref)} "
              f"dist={ {v: nms_ref.count(v) for v in sorted(set(nms_ref))} }")

    # Per-read full base list for alt reads: report mismatches relative to reference along read
    for pr in alt_reads:
        aln = pr.alignment
        qp = pr.query_position
        bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
        mism = []
        # get aligned pairs (query pos, ref pos) and compare query base to locus reference
        # Use fetch of the reference? Not available inline; instead, compare against MD/NM.
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        print(f"-- alt read: strand={'-' if aln.is_reverse else '+'} start={aln.reference_start} "
              f"qpos={qp} enddist={min(qp, (aln.query_length or len(aln.query_sequence))-1-qp)} "
              f"BQ={bq} MQ={int(aln.mapping_quality)} NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
              f"MD={md} mate_supp={aln.is_proper_pair}")
        # parse MD to find mismatch positions and their query bases
        if md is not None:
            import re
            refpos = aln.reference_start
            qidx = 0
            ci = 0
            cig = aln.cigartuples
            # walk cigar and MD simultaneously: simplistic — map each aligned op
            md_ops = []
            j = 0
            num = ""
            while j < len(md):
                c = md[j]
                if c.isdigit():
                    num += c
                else:
                    if num:
                        md_ops.append(("M", int(num))); num = ""
                    if c == "^":
                        k = j + 1
                        dels = ""
                        while k < len(md) and k if False else False: break
                        break
                    md_ops.append((c, None))
                j += 1
            if num:
                md_ops.append(("M", int(num)))
            # simpler: walk reference coords from MD
            rp = aln.reference_start
            mis_positions = set()
            j = 0
            num = ""
            while j < len(md):
                c = md[j]
                if c.isdigit():
                    num += c
                else:
                    if num:
                        rp += int(num); num = ""
                    if c in "ACGTN":
                        mis_positions.add(rp)
                        rp += 1
                    elif c == "^":
                        j += 1
                        while j < len(md) and md[j].isalpha():
                            j += 1
                        continue
                j += 1
            if num:
                rp += int(num)
            # now map query positions for those reference positions
            aps = aln.get_aligned_pairs(matches_only=True)
            qmap = {rp: qp for qp, rp in aps}
            mm_str = []
            for rp in sorted(mis_positions):
                qp = qmap.get(rp)
                if qp is None:
                    continue
                mm_str.append(f"{rp}{aln.query_sequence[qp].upper()}(Q{int(aln.query_qualities[qp])})")
            print(f"   MD-mismatches ({len(mm_str)}): " + " ".join(mm_str))
            # distance of read from the variant position
            print(f"   read span: {aln.reference_start}-{aln.reference_end} len={aln.query_length}")

for bam, label in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    sample_profile(bam, label)
    bam.close()