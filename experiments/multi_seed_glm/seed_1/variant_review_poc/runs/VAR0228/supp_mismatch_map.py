#!/usr/bin/env python
"""VAR0228 supplemental 3: for each alt-supporting read, list EVERY mismatch
against a locally-derived consensus across the read's full aligned span.
Consensus per column = majority base among primary reads with MQ>=30.
Also report each read's base at the nearby hotspot 17037897.
Uses only the two alignment files via bam_access. No verdict emitted.
"""
import argparse, json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

ap = argparse.ArgumentParser()
ap.add_argument("--chrom", required=True)
ap.add_argument("--pos", required=True, type=int)
ap.add_argument("--ref", required=True)
ap.add_argument("--alt", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
pos0 = a.pos - 1
ref = a.ref.upper(); alt = a.alt.upper()
REG_LO, REG_HI = pos0 - 2000, pos0 + 2000   # consensus region (covers all alt read spans)
report = {"locus": f"{a.chrom}:{a.pos}", "consensus_region": [REG_LO + 1, REG_HI]}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # 1) consensus over region
    colcounts = {}
    for col in bam.pileup(a.chrom, REG_LO, REG_HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if aln.mapping_quality < 30:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            tot = sum(counts.values())
            best, nbest = max(counts.items(), key=lambda kv: kv[1])
            colcounts[col.reference_pos] = (best, tot, nbest / tot)
    # 2) reads carrying alt at locus
    altreads = []
    for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != alt:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            altreads.append(aln)
    reads = []
    for aln in altreads:
        mism = []
        covered_hot = None
        rp = aln.reference_start
        qp = 0
        for op, l in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(l):
                    p = rp + k
                    if p == pos0 - 76:  # hotspot 17037897 (1-based) -> pos0-76? 17037897-1-(17037972)= -76
                        covered_hot = aln.query_sequence[qp + k].upper() if aln.query_sequence else None
                    cinfo = colcounts.get(p)
                    if cinfo is None:
                        continue
                    qb = aln.query_sequence[qp + k].upper() if aln.query_sequence else None
                    if qb and qb != cinfo[0] and cinfo[1] >= 8 and cinfo[2] >= 0.75:
                        bq = aln.query_qualities[qp + k] if aln.query_qualities else None
                        mism.append(dict(pos1=p + 1, read_base=qb, cons=cinfo[0],
                                         bq=bq, at_locus=(p == pos0)))
                rp += l; qp += l
            elif op == 1:
                for k in range(l):
                    p = rp + qp + k if False else None
                mism.append(dict(pos1=rp + 1, ins=True, len=l, at_locus=(rp == pos0)))
                qp += l
            elif op == 2:
                mism.append(dict(pos1=rp + 1, del_=True, len=l, at_locus=(rp <= pos0 < rp + l)))
                rp += l
            elif op == 3:
                mism.append(dict(pos1=rp + 1, skip=True, len=l, at_locus=(rp <= pos0 < rp + l)))
                rp += l
            elif op == 4:
                qp += l
        reads.append(dict(qname=aln.query_name, mapq=aln.mapping_quality,
                          is_rev=aln.is_reverse, span=[aln.reference_start + 1,
                                                       aln.reference_end or 0],
                          cigar="".join(f"{l}{'MIDNSHPX*='[op]}" for op, l in (aln.cigartuples or [])),
                          base_at_hotspot_17037897=covered_hot,
                          mismatches_vs_consensus=mism,
                          n_mismatch=len(mism),
                          n_mismatch_outside_locus=sum(1 for m in mism if not m.get("at_locus"))))
    report[tag] = dict(alt_reads=reads)
    bam.close()

with open(a.out, "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print(json.dumps(report, indent=2, default=str))