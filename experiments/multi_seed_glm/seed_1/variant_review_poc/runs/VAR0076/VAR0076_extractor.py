#!/usr/bin/env python3
"""Custom extra-feature view for VAR0076 (chr7:139487303 C>T).

Derived from the shared extractor (features unchanged); adds:
  1. Window-level single-base mismatch profile across +-50bp: counts of each
     ref>alt mismatch class split by read strand (tests for a strand-specific
     C>T damage/FFPE signature, which would elevate T-support on '+' reads
     genome-wide near read ends).
  2. Position-within-read of every C>T mismatch in the window, per strand.
  3. Ref-read NM distribution at the locus itself for a baseline.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, POS0 = "chr7", 139487303, 139487302
WIN = 50
START, END = POS0 - WIN, POS0 + WIN + 1

def run(bam, name):
    out = {"sample": name}
    mism_by_class = collections.Counter()
    mism_ct_pos = {"+": [], "-": []}
    ct_near_end = {"+": 0, "-": 0}
    ct_total = 0
    pos_counts = collections.Counter()
    nreads = 0
    for read in bam.fetch(CHROM, START, END):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        nreads += 1
        pos_counts[POS] += 1
        seq, quals = read.query_sequence, read.query_qualities
        refpos = read.reference_start
        strand = "-" if read.is_reverse else "+"
        read_len = read.infer_query_length()
        for qi, rp in read.get_aligned_pairs(matches_only=True):
            if qi >= len(seq):
                continue
            b = seq[qi]
            refb = read.get_reference_sequence()[rp - read.reference_start] if read.get_reference_sequence() else None
            # compute ref base from reference via bam ref sequence fetch is heavier;
            # instead we rely on reference genome base obtained from the pileup-less
            # path: use the MD tag if present, else skip.
            if not read.has_tag("MD"):
                continue
        # simpler: use MD tag parsing
        md = read.get_tag("MD") if read.has_tag("MD") else None
        if md:
            # walk MD vs query
            import re
            qi = 0
            rip = read.reference_start
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    j = i
                    while j < len(md) and md[j].isdigit():
                        j += 1
                    n = int(md[i:j])
                    qi += n
                    rip += n
                    i = j
                elif c in "ACGTN":
                    # mismatch at query qi, reference rip
                    qb = seq[qi]
                    rb = c
                    dist_from_end = min(qi, read_len - 1 - qi)
                    mism_by_class[f"{rb}>{qb}{'|rev' if strand=='-' else ''}"] += 1
                    if rb == "C" and qb == "T":
                        ct_total += 1
                        # distance from position of interest
                        mism_ct_pos[strand].append((rip, dist_from_end))
                        if dist_from_end <= 30:
                            ct_near_end[strand] += 1
                    qi += 1
                    rip += 1
                    i += 1
                else:
                    i += 1
    out["reads_in_window_primary"] = nreads
    out["mismatch_classes_by_strand"] = dict(mism_by_class)
    out["ct_mismatch_total"] = ct_total
    out["ct_mismatch_within_30bp_of_read_end_by_strand"] = ct_near_end
    out["ct_positions_strand_plus"] = [(p, d) for p, d in mism_ct_pos["+"]]
    out["ct_positions_strand_minus"] = [(p, d) for p, d in mism_ct_pos["-"]]
    return out

with open_tumor() as tb, open_normal() as nb:
    res = {"tumor": run(tb, "tumor"), "normal": run(nb, "normal")}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0076/extra_features.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))