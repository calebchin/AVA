#!/usr/bin/env python
"""Per-alt-read mismatch detail for VAR0190 (positions, consensus, BQ, cycle)."""
import json, os, sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 126623823, "G", "T"
POS0 = POS1 - 1
W = 60

bam = bam_access.open_tumor()
per_read = collections.defaultdict(dict)
meta = {}
for col in bam.pileup(CHROM, max(POS0 - W, 0), POS0 + W + 1, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or pr.query_position is None:
            continue
        key = (aln.query_name, bool(aln.is_reverse), int(aln.reference_start))
        per_read[key][p] = aln.query_sequence[pr.query_position].upper()
        meta[key] = (int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None,
                     pr.query_position, aln.query_length or len(aln.query_sequence))
bam.close()

consensus = {}
for p in range(max(POS0 - W, 0), POS0 + W + 1):
    b = collections.Counter(d.get(p) for d in per_read.values() if d.get(p))
    if b:
        consensus[p] = b.most_common(1)[0][0]

alt_reads = []
for k, bmap in per_read.items():
    if bmap.get(POS0) != ALT:
        continue
    bq, qp, qlen = meta[k]
    mism = []
    for p, bb in sorted(bmap.items()):
        if consensus.get(p) and consensus[p] != bb:
            mism.append(dict(pos=p + 1, dist_from_variant=p - POS0,
                             consensus=consensus[p], seen=bb,
                             bq=meta[k][0] if p == POS0 else None,
                             dist_from_read_end=min(qp, qlen - 1 - qp) if p == POS0 else None,
                             cycle=qp if p == POS0 else None,
                             cycle_frac=round(qp / max(qlen - 1, 1), 3) if p == POS0 else None))
    alt_reads.append(dict(qname=k[0], is_rev=k[1], ref_start=k[2],
                          var_bq=bq, var_cycle=qp, qlen=qlen, nm_mismatches=len(mism),
                          mismatches=mism))
# reference-read mismatch burden for comparison (how many ref reads have any extra mismatch)
ref_any, ref_clean = 0, 0
for k, bmap in per_read.items():
    bb = bmap.get(POS0)
    if bb != REF:
        continue
    if any(consensus.get(p) and consensus[p] != b and p != POS0 for p, b in bmap.items()):
        ref_any += 1
    else:
        ref_clean += 1

out = dict(alt_reads=alt_reads, ref_reads_with_extra_mismatch=ref_any,
           ref_reads_clean=ref_clean)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0190/mm_detail.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))