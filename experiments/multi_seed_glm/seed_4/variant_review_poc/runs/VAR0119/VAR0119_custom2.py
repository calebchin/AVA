#!/usr/bin/env python
"""Deeper check VAR0119: mates of alt-supporting fragments; mismatch profile of alt
reads vs local consensus; strand-resolved error context."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 161359373, "A", "T"
POS0 = POS1 - 1
WIN = 15
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0119/evidence_custom2.json"

alt_names = set()
site_reads = {}
bam0 = bam_access.open_tumor()
for col in bam0.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                       max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if pr.query_position is None:
            continue
        b = aln.query_sequence[pr.query_position].upper()
        key = aln.query_name
        site_reads.setdefault(key, []).append(dict(
            base=b, rev=aln.is_reverse, mq=aln.mapping_quality,
            start=aln.reference_start, mate_start=aln.next_reference_start,
            mate_rev=aln.mate_is_reverse, qpos=pr.query_position))
    alt_names = {k for k, v in site_reads.items() if any(r["base"] == ALT for r in v)}
bam0.close()

# local consensus over +/-15
bam = bam_access.open_tumor()
consensus = {}
for col in bam.pileup(CHROM, POS0-WIN, POS0+WIN+1, truncate=False, stepper="nofilter",
                      max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    cnt = {}
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.query_position is None:
            continue
        b = a.query_sequence[pr.query_position].upper()
        cnt[b] = cnt.get(b, 0) + 1
    if cnt:
        consensus[p+1] = max(cnt, key=cnt.get)

# for each alt read, fetch full alignment and count mismatches vs consensus
def mism_base(want, mism):
    for m in mism:
        if m["pos"] in want:
            return f"{m['from_']}>{m['to']}@bq{m['bq']}"
    return "ref"

alt_read_detail = []
for name in sorted(alt_names):
    for aln in bam.fetch(CHROM, POS0-WIN, POS0+WIN+1):
        if aln.query_name != name or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        quals = aln.query_qualities
        mism = []
        for rp, qp in aln.get_aligned_pairs(matches_only=True):
            if qp is None or qp >= len(seq):
                continue
            b = seq[qp].upper()
            c = consensus.get(rp+1)
            if c and b != c:
                mism.append(dict(pos=rp+1, from_=c, to=b, bq=int(quals[qp]),
                                 dist_to_site=rp+1-POS1,
                                 dist_from_read_left=qp, dist_from_read_right=len(seq)-1-qp))
        has_site = any(m["pos"] == POS1 for m in mism)
        mate_cov = None
        ms = aln.next_reference_start
        if ms is not None and ms <= POS0 < (ms + 100000):
            # try to see if mate overlaps site: fetch mate region reads with same name
            for m in bam.fetch(CHROM, max(0, POS0-200), POS0+200):
                if m.query_name == name and m.is_reverse != aln.is_reverse and not (m.is_secondary or m.is_supplementary):
                    try:
                        pairs = dict((rp, m.query_sequence[qp].upper()) for rp, qp in m.get_aligned_pairs(matches_only=True))
                        mate_cov = pairs.get(POS0, "not_covered")
                    except Exception:
                        mate_cov = "err"
        alt_read_detail.append(dict(
            name=name, rev=aln.is_reverse, start=aln.reference_start, cigar=aln.cigartuples,
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            mq=aln.mapping_quality, base_at_site=mism_base([POS1], mism),
            mismatches=mism, mate_base_at_site=mate_cov))
    # end for fetch loop

bam.close()
with open(OUT, "w") as fh:
    json.dump(dict(alt_names=sorted(alt_names), alt_read_detail=alt_read_detail), fh, indent=2)
print(json.dumps(alt_read_detail, indent=1))