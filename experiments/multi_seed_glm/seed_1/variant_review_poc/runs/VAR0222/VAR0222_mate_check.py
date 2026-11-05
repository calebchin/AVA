#!/usr/bin/env python
"""VAR0222 targeted checks: full-read quality of alt reads, full-read mismatch
profile vs pseudo-ref, and mate-pair coverage/allele at the locus."""
import os, sys, json
from collections import Counter, defaultdict
import statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS1, POS0, FLANK = 183067824, 183067823, 30

bam = bam_access.open_tumor()

# pseudo-ref over wider window using high-BQ primary reads
from collections import namedtuple
colmap = defaultdict(list)
for col in bam.pileup("chr1", POS0 - FLANK, POS0 + FLANK + 1, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        colmap[col.reference_pos].append((pr.query_position, aln))
pref = {}
for p, rows in colmap.items():
    c = Counter()
    for q, aln in rows:
        if q is None or aln.is_duplicate or aln.query_qualities is None:
            continue
        if aln.query_qualities[q] >= 30:
            c[aln.query_sequence[q].upper()] += 1
    pref[p] = c.most_common(1)[0][0] if c else None

alt_reads = []
for q, aln in colmap[POS0]:
    if q is None or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
        continue
    if aln.query_sequence[q].upper() == "T":
        alt_reads.append((aln, q))

print("n alt (non-dup view, ignore_overlaps=True):", len(alt_reads))
for aln, q in alt_reads:
    qs, ql = aln.query_sequence, aln.query_qualities
    mean_bq = round(float(st.mean(ql)), 1)
    frac_low = round(sum(1 for b in ql if b < 20) / len(ql), 3)
    # full-read mismatch count vs pseudo-ref over aligned span
    mism_full = 0
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if pref.get(rp) and qs[qp].upper() != pref[rp]:
            mism_full += 1
    try:
        nm = aln.get_tag("NM")
    except KeyError:
        nm = None
    m = bam.mate(aln)
    mate_info = None
    if m is not None and not m.is_unmapped:
        # does mate cover the locus, and with what base?
        mb = mq = None
        if m.reference_start <= POS0 < m.reference_end:
            pairs = dict((rp, qp) for qp, rp in m.get_aligned_pairs(matches_only=True))
            if POS0 in pairs:
                qp = pairs[POS0]
                mb = m.query_sequence[qp].upper()
                mq = int(m.query_qualities[qp])
        mate_info = dict(start=m.reference_start, end=m.reference_end, rev=m.is_reverse,
                         covers_locus=(m.reference_start <= POS0 < m.reference_end),
                         mate_base_at_locus=mb, mate_bq_at_locus=mq,
                         mate_mapq=m.mapping_quality, mate_dup=m.is_duplicate)
    # local quality window around the variant base in this read
    lo, hi = max(0, q - 4), min(len(ql), q + 5)
    print(json.dumps(dict(name=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                          qpos=q, end_dist=min(q, len(ql) - 1 - q), bq_at_locus=int(ql[q]),
                          mapq=aln.mapping_quality, dup=aln.is_duplicate,
                          read_len=len(ql), mean_bq_full=mean_bq, frac_bq_lt20=frac_low,
                          nm=nm, mism_full_vs_consensus=mism_full,
                          bq_window_locus_pm4=dict(zip(range(lo - q, hi - q), [int(x) for x in ql[lo:hi]])),
                          mate=mate_info)))
bam.close()