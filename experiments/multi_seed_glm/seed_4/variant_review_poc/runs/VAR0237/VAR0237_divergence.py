#!/usr/bin/env python
"""For each tumor alt read at chr20:29359345 G>T, compare its full aligned span
against the local pileup consensus (built from high-MQ ref reads), to test whether
the 6 alt reads share a divergent haplotype beyond the single G>T (mismap/paralog
signature) or are locally identical except for the G>T.
Also: depth profile +-60bp in tumor and normal.
"""
import sys, collections, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
ALT_QNAMES = None

# 1) collect the 6 alt read names from pileup at locus
bt = bam_access.open_tumor()
alt_names = []
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if pr.query_position is not None and a.query_sequence and \
                a.query_sequence[pr.query_position].upper() == "T":
            alt_names.append(a.query_name)
print("alt read names:", alt_names)

# 2) fetch all reads overlapping a wide region and build a consensus from
#    high-MQ (>=30) primary reads
span_lo, span_hi = POS0 - 200, POS0 + 200
cov = collections.defaultdict(collections.Counter)   # refpos -> base counter (mq>=30 primary)
reads_by_name = collections.defaultdict(list)
for a in bt.fetch(CHROM, max(0, span_lo), span_hi):
    if a.is_secondary or a.is_supplementary or a.is_duplicate:
        continue
    reads_by_name[a.query_name].append(a)
    if a.mapping_quality >= 30:
        for qpos, refpos in a.get_aligned_pairs(matches_only=True):
            if span_lo <= refpos < span_hi and a.query_sequence:
                cov[refpos][a.query_sequence[qpos].upper()] += 1
bt.close()

# consensus: majority base (weighted) where depth >= 10
consensus = {}
for p in sorted(cov):
    c = cov[p]
    tot = sum(c.values())
    if tot >= 10:
        b, n = c.most_common(1)[0]
        consensus[p] = (b, tot, n)

# 3) for each alt read, count mismatches vs consensus over its aligned span,
#    and list their reference positions
print("\nPer-alt-read divergence vs local consensus (only positions with depth>=10):")
profiles = {}
for qn in alt_names:
    for a in reads_by_name.get(qn, []):
        if a.is_secondary or a.is_supplementary:
            continue
        mism = []
        for qpos, refpos in a.get_aligned_pairs(matches_only=True):
            if refpos in consensus and a.query_sequence:
                b = a.query_sequence[qpos].upper()
                cb, tot, n = consensus[refpos]
                if b != cb and cov[refpos][b] / tot < 0.35:   # read carries a clear minority base
                    mism.append((refpos + 1, cb, b))
        profiles.setdefault(qn, []).append((int(a.reference_start), a.mapping_quality,
                                            int(a.get_tag("NM")) if a.has_tag("NM") else None,
                                            mism))
for qn in alt_names:
    for (start, mq, nm, mism) in profiles[qn]:
        print(f"  {qn} start={start+1} mq={mq} NM={nm} mism_vs_consensus={len(mism)}: "
              f"{[f'{p}:{r}>{b}' for p, r, b in mism][:20]}")

# 4) depth profile +-60
print("\nDepth profile +-60bp, TUMOR")
bn = bam_access.open_normal()
for tag, bam in (("TUMOR", bt_read := None),):
    pass
bt2 = bam_access.open_tumor()
def depth_profile(bam, tag):
    out = []
    for col in bam.pileup(CHROM, POS0 - 60, POS0 + 60, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        prims = [pr for pr in col.pileups if not (pr.alignment.is_secondary or
                 pr.alignment.is_supplementary or pr.alignment.is_duplicate)]
        out.append((col.reference_pos + 1, len(prims)))
    print(tag, " ".join(f"{p}:{d}" for p, d in out))
depth_profile(bt2, "TUMOR ")
depth_profile(bn, "NORMAL")