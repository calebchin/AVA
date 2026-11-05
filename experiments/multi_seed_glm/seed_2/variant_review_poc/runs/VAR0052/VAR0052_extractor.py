#!/usr/bin/env python
"""VAR0052 extra read-level views (copy of shared extractor, extended).

Changes vs shared script:
- Windowed scan +/-6 bp around the locus: per-position alt-allele counts in
  tumor and normal, to spot a neighboring-error/homopolymer artifact context.
- Exhaustive N-count at the locus (both samples, min_bq=0, no filters),
  including MQ0/low-MQ reads and indel/skip signatures at the locus.
- Per-alt-read detail: read length, mate positions, and whether alt reads'
  fragment starts are tightly clustered (PCR-stack check).
"""
import os, sys, json, collections

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access
import pysam

CHROM, POS1, REF, ALT, FLANK = "chr17", 73387878, "G", "T", 6
pos0 = POS1 - 1
out = {"locus": f"{CHROM}:{POS1}", "flank": FLANK, "window": {}}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    win = {}
    # windowed per-position counts
    for col in bam.pileup(CHROM, pos0 - FLANK, pos0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < pos0 - FLANK or p > pos0 + FLANK:
            continue
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is not None and aln.query_sequence is not None:
                c[aln.query_sequence[q].upper()] += 1
        win[p + 1] = dict(c)
    # locus detail incl. low-MQ and indels
    locus = dict(total=0, ALT=0, ALT_ltMQ20=0, MQ_hist={}, indel_here=0, skip_here=0,
                 alt_by_readlen={}, alt_starts=[], alt_mate_span=None)
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            locus["total"] += 1
            if pr.indel != 0:
                locus["indel_here"] += 1
            q = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            base = aln.query_sequence[q].upper() if (q is not None and aln.query_sequence is not None) else "SKIP/DEL"
            if base == "SKIP/DEL":
                locus["skip_here"] += 1
                continue
            mq = int(aln.mapping_quality)
            locus["MQ_hist"][mq] = locus["MQ_hist"].get(mq, 0) + 1
            if base == ALT:
                locus["ALT"] += 1
                if mq < 20:
                    locus["ALT_ltMQ20"] += 1
                locus["alt_by_readlen"][aln.query_length or -1] = locus["alt_by_readlen"].get(aln.query_length or -1, 0) + 1
                locus["alt_starts"].append(int(aln.reference_start))
    starts = sorted(locus["alt_starts"])
    locus.pop("SKIP/DEL", None)
    if starts:
        locus["alt_start_span"] = starts[-1] - starts[0]
    mate_pairs = set()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[q].upper() == ALT and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary):
                mate_pairs.add((int(aln.reference_start), aln.reference_id,
                                tuple(aln.cigartuples or ())))
    locus["alt_distinct_start_cigar_combos"] = len(mate_pairs)
    out["window"][name] = {"positions": win, "locus": locus}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0052/extra_context.json", "w") as f:
    json.dump(out, f, indent=2)

for name in ("tumor", "normal"):
    d = out["window"][name]
    print(f"== {name} ==", "locus:", d["locus"])
    alt_pos = {p: c.get(ALT, 0) for p, c in d["positions"].items()}
    print(" window ALT-T counts:", {p: v for p, v in sorted(alt_pos.items()) if v})
    loc = d["locus"]
    print(" locus:", {k: v for k, v in loc.items() if k not in ("alt_starts",)})