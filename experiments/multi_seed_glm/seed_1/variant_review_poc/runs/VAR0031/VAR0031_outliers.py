#!/usr/bin/env python
"""VAR0031: full detail on the two high-BQ flank miscalls (BQ>=25) and their
reads, plus which cycles the 3 tumor G calls fall at; compare miscall-position
offsets (cycle position) of locus calls vs flank calls."""
import sys
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS0 = 73231719
HALF = 30


def scan(bam, label):
    out = []
    for col in bam.pileup("chr2", POS0 - HALF, POS0 + HALF + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        cnt = {}
        entries = []
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            cnt[b] = cnt.get(b, 0) + 1
            tot += 1
            entries.append((b, pr, aln, qp))
        if tot < 5:
            continue
        cons = max(cnt, key=cnt.get)
        for b, pr, aln, qp in entries:
            if b == cons:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
            if bq >= 25:
                # cycle offset within the read
                cigar_off = None
                r = []
                cig = aln.cigartuples
                # compute query offset of qpos relative to the first aligned base,
                # accounting for leading softclips
                lead = cig[0][1] if cig and cig[0][0] == 4 else 0
                r.append(dict(label=label, pos=p + 1, base=b, bq=bq,
                              mq=int(aln.mapping_quality),
                              read=("R1" if aln.is_read1 else "R2"),
                              fwd=not aln.is_reverse,
                              refstart=int(aln.reference_start), refend=int(aln.reference_end),
                              qpos_in_alignment=qp, cigar=aln.cigarstring,
                              softclip=(lead if cig and cig[0][0] == 4 else 0),
                              qname=aln.query_name,
                              nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
                out.extend(r)
    return out


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
print("High-BQ (>=25) miscalls in flank window:")
for r in scan(bt, "T") + scan(bn, "N"):
    print("   ", r)
bt.close(); bn.close()