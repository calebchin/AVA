#!/usr/bin/env python
"""Final checks for VAR0074:
(a) exact MAPQ histograms for ref vs alt reads at the site (both samples);
(b) mate-pair coordinates of alt reads vs ref reads (proper nearby mate = real
    fragment cross-map excluded; displaced/odd mate = artifact clue);
(c) reverse-read ref counts near the site to sanity-check strand representation.
"""
import json, collections, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 13378066, "C", "T"
POS0 = POS1 - 1

def scan(bam, tag):
    hist_ref, hist_alt = collections.Counter(), collections.Counter()
    alt_mates, ref_mates = [], []
    strand_ref = collections.Counter()
    for pcol in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0):
        if pcol.reference_pos != POS0:
            continue
        for pr in pcol.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            mq = int(a.mapping_quality)
            is_rev = a.is_reverse
            try:
                m = bam.mate(a)
                mref, mpos = m.reference_name, m.reference_start
            except Exception:
                mref, mpos = None, None
            info = dict(strand=("-" if is_rev else "+"), mapq=mq,
                        mate_chrom=mref, mate_start=mpos,
                        own_start=a.reference_start,
                        read1=int(a.is_read1), dist_start=POS0 - a.reference_start)
            if b == REF:
                hist_ref[mq] += 1
                strand_ref[("-" if is_rev else "+")] += 1
                if len(ref_mates) < 200:
                    ref_mates.append(info)
            elif b == ALT:
                hist_alt[mq] += 1
                alt_mates.append(info)
    mate_far_alt = sum(1 for m in alt_mates
                       if m["mate_chrom"] not in (None, CHROM)
                       or (m["mate_chrom"] == CHROM and abs(m["mate_start"] - POS0) > 1000))
    mate_far_ref = sum(1 for m in ref_mates
                       if m["mate_chrom"] not in (None, CHROM)
                       or (m["mate_chrom"] == CHROM and abs(m["mate_start"] - POS0) > 1000))
    print(f"== {tag} ==")
    print(" ref MAPQ hist:", dict(sorted(hist_ref.items())))
    print(" alt MAPQ hist:", dict(sorted(hist_alt.items())))
    print(" ref strand:", dict(strand_ref))
    print(" alt mates far (>1kb or other chrom):", mate_far_alt, "of", len(alt_mates))
    print(" ref mates far:", mate_far_ref, "of", len(ref_mates))
    for m in sorted(alt_mates, key=lambda x: x["mapq"]):
        print("  alt", m)
    return dict(hist_ref=dict(hist_ref), hist_alt=dict(hist_alt))

out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    out[tag] = scan(bam, tag)
    bam.close()
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0074/mate_check.json", "w"), indent=2)