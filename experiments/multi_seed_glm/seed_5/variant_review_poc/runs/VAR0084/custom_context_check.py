#!/usr/bin/env python
"""Custom context check for VAR0084 chr8:118641804 G>T.
(1) Per-column pileup over +/-10bp window: consensus vs minority mismatches,
    and whether alt reads carry extra minority mismatches (context error signature).
(2) Fragment family structure of alt reads (start positions, dups, proper pairs).
(3) Neighboring sites with nonzero alt counts (nearby variants / localized error).
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr8", 118641804
POS0 = POS1 - 1
WIN = 10

def window_pileup(bam, label):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        rpos = col.reference_pos
        cnt = collections.Counter()
        alt_read_starts = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None:
                cnt["indel/skip"] += 1
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else 0
            cnt[b] += 1
            if b not in ("indel/skip",):
                cnt[(b, "_q_lt20")] += 1 if bq < 20 else 0
            if rpos == POS0 and b.upper() == "T":
                alt_read_starts.append((aln.reference_start, aln.query_name,
                                        aln.is_reverse, aln.mapping_quality,
                                        aln.is_duplicate, aln.is_proper_pair))
        cols[rpos] = cnt
    nonconsensus = {}
    for rpos in sorted(cols):
        cnt = cols[rpos]
        bases = {k: v for k, v in cnt.items() if isinstance(k, str) and len(k) == 1}
        if not bases:
            continue
        tot = sum(bases.values())
        cons, consn = max(bases.items(), key=lambda x: x[1])
        noncons = tot - consn
        if rpos == POS0 or noncons > 0:
            nonconsensus[POS1 + (rpos - POS0)] = dict(cons=cons, consN=consn,
                                                      noncons=noncons,
                                                      detail=dict(bases),
                                                      indelOrSkip=cnt.get("indel/skip", 0))
    print("###", label)
    print(json.dumps(nonconsensus, indent=None))
    return nonconsensus

def alt_family(bam, label):
    fam = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary:
            continue
        qp_seq = aln.query_sequence
        # find base at site
        b = None
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                b = qp_seq[qpos].upper()
        if b == "T":
            fam.append(dict(qname=aln.query_name, start=aln.reference_start,
                            mate_ref=aln.next_reference_start,
                            rev=aln.is_reverse, dup=aln.is_duplicate,
                            proper=aln.is_proper_pair, mapq=aln.mapping_quality,
                            tlen=aln.template_length))
    return fam

for open_fn, label in [(bam_access.open_normal, "NORMAL"), (bam_access.open_tumor, "TUMOR")]:
    bam = open_fn()
    window_pileup(bam, label)
    fam = alt_family(bam, label)
    if label == "TUMOR":
        starts = sorted(f["start"] for f in fam)
        print("ALT start positions:", starts)
        print("n_alt_reads:", len(fam), "distinct_starts:", len(set(starts)),
              "dups:", sum(f["dup"] for f in fam), "proper:", sum(f["proper"] for f in fam))
        for f in fam:
            print(json.dumps(f))
    bam.close()