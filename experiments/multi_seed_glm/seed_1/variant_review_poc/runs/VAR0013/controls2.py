#!/usr/bin/env python
"""VAR0013 follow-up 2:
  * window-wide NM baseline (all primary reads +/-100bp) vs alt reads' NM
  * alt-read extra mismatch positions via MD tag (reference-relative), to see
    whether the 3 alt reads share a convergent mismatch pattern
"""
import sys, re, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1
FLANK = 150

def md_mismatches(a):
    md = a.get_tag("MD") if a.has_tag("MD") else None
    if md is None:
        return None
    out = []          # (refpos_1based, distance-into-read-of-mismatch)
    rp = a.reference_start + 1
    qi = 0
    for num, op in re.findall(r"(\d+)|([ACGTN]|\^[ACGTN]+)", md):
        if num:
            n = int(num); rp += n; qi += n
        elif op.startswith("^"):
            d = len(op) - 1; rp += d  # deletion in read; query does not advance
        else:
            out.append((rp, qi, op))  # mismatch: ref base 'op' at rp, read base unknown via md
            rp += 1; qi += 1
    # read base at each mismatch: walk aligned pairs
    res = []
    for m in out:
        res.append(dict(refpos=m[0], into_read=m[1], refbase_expected=m[2]))
    return res

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    nms, md_missing = [], 0
    for a in bam.fetch(CHROM, POS0 - FLANK, POS0 + 1 + FLANK):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        n = a.get_tag("NM") if a.has_tag("NM") else None
        if n is not None:
            nms.append(n)
        if not a.has_tag("MD"):
            md_missing += 1
    print(f"== {tag} window +/-{FLANK}: n_reads={len(nms)} md_missing={md_missing}")
    print(f"   NM dist: 0:{nms.count(0)} 1:{nms.count(1)} 2:{nms.count(2)} 3:{nms.count(3)} 4+:{sum(1 for x in nms if x>=4)}")
    print(f"   NM mean={round(float(st.mean(nms)),3)} median={st.median(nms)} max={max(nms)}")
    # alt reads MD detail
    pos_alt = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        q = None
        try:
            q = a.get_aligned_pairs()[0]
        except Exception:
            pass
        if a.query_sequence is None:
            continue
        # find query pos of our locus
        qp = None
        for p, qq in a.get_aligned_pairs():
            if p == POS0:
                qp = qq
                break
        if qp is None:
            continue
        base = a.query_sequence[qp].upper()
        if base != ALT:
            continue
        m = md_mismatches(a)
        print(f"   ALT {a.query_name} mq={a.mapping_quality} bq={int(a.query_qualities[qp])} "
              f"rev={a.is_reverse} md={a.get_tag('MD') if a.has_tag('MD') else None} "
              f"mismatches(refpos,into_read,refbase)={[(r['refpos'], r['into_read'], r['refbase_expected']) for r in (m or [])]}")
    bam.close()