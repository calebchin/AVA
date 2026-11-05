#!/usr/bin/env python
"""Deeper look: dup-flagged alt read, mismatch positions on alt reads, +/-window alt signal."""
import os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access, pysam

CHROM, POS1, REF, ALT = "chr3", 67167174, "C", "A"
POS0 = POS1 - 1

bt = bam_access.open_tumor()

# All reads at site including dup/sec
names_at_site = {}
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None: continue
        names_at_site[a.query_name] = dict(
            qpos=pr.query_position, base=a.query_sequence[pr.query_position].upper(),
            bq=int(a.query_qualities[pr.query_position]) if a.query_qualities else None,
            rev=a.is_reverse, dup=a.is_duplicate, sec=a.is_secondary or a.is_supplementary,
            mapq=a.mapping_quality)

print("== all base-supporting reads at site (incl dup/sec) ==")
from collections import Counter
c = Counter((v["base"], v["rev"], v["dup"]) for v in names_at_site.values())
print("base/strand/dup -> count:", dict(c))

# Mismatch positions on the alt reads within the read, and their qualities
print("\n== alt-read mismatch detail (window site-30..site+30) ==")
alt_names = [n for n, v in names_at_site.items() if v["base"] == ALT]
for n in alt_names:
    for col in bt.pileup(CHROM, POS0-30, POS0+30, truncate=False, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pass
    break  # fetch reads directly instead
for a in bt.fetch(CHROM, POS0-30, POS0+30):
    if a.query_name not in alt_names: continue
    seq = a.query_sequence; quals = a.query_qualities
    mm = []
    # walk aligned pairs via cigartuples
    rp = a.reference_start; qp = 0
    for op, l in (a.cigartuples or []):
        if op in (0, 7, 8):  # M/=/X
            for i in range(l):
                rpos = rp + i
                if POS0-30 <= rpos < POS0+30:
                    refbase = None
                    q_ = seq[qp+i].upper(); qq = quals[qp+i] if quals else None
                    if rpos == POS0:
                        mm.append((rpos, "SITE", q_, qq))
            rp += l; qp += l
        elif op == 1:  # I
            rp += 0; qp += l
        elif op == 2:  # D
            rp += l
        else:
            pass
    # find actual mismatches against reference using get_aligned_pairs with seq comparison needs ref; approximate: NM-based only
    print(f"{a.query_name}: rev={a.is_reverse} NM={a.get_tag('NM')} site_base_ctx_detail_pairs={mm[:1]}")

# Simpler: use pileup per-column around site to see low-freq non-ref bases in +/-10bp (context of local error run)
print("\n== low-freq non-ref signal in +/-10bp (tumor) ==")
for p in range(POS0-10, POS0+11):
    cnt = Counter(); bq_nonref = []
    tot = 0
    for col in bt.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            if pr.query_position is None or pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate:
                continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            q = pr.alignment.query_qualities[pr.query_position] if pr.alignment.query_qualities else 0
            cnt[b] += 1; tot += 1
            if b != "C":
                bq_nonref.append((b, q))
    nonref = {b: n for b, n in cnt.items() if b != "C"}
    print(f"pos {p+1}: depth={tot} bases={dict(cnt)} nonref={nonref} nonref_bq={bq_nonref}")
bt.close()