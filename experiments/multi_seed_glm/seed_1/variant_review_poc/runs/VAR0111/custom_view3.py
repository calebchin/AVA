#!/usr/bin/env python
"""Third custom view: wide-window error background + start-position enrichment for VAR0111."""
import sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 28190250
POS0 = POS1 - 1

summary = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # wide per-position non-consensus counts, 1-based 28190100..28190400
    mism = collections.Counter()
    depth = collections.Counter()
    tot_reads_bp = 0
    tot_err_bp = 0
    for col in bam.pileup(CHROM, POS1 - 170, POS1 + 150, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        cnt = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            cnt[aln.query_sequence[pr.query_position].upper()] += 1
        depth[p1] = sum(cnt.values())
        if cnt and p1 != POS1:
            top, ntop = cnt.most_common(1)[0]
            for b, n in cnt.items():
                if b != top:
                    mism[p1] += n
                    tot_err_bp += n
            tot_reads_bp += sum(cnt.values())
    # start-position enrichment: reads covering locus grouped by 1-based start, base at locus
    grp = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            grp[int(aln.reference_start) + 1][b] += 1
    # locus-read start window context: starts of alt reads and total reads starting in those
    alt_starts = sorted(s for s, c in grp.items() if c.get("A", 0))
    summary[name] = dict(
        locus_positions_with_errors=[(p, n) for p, n in sorted(mism.items())],
        total_bp=tot_reads_bp, total_err=tot_err_bp,
        err_rate=round(tot_err_bp / tot_reads_bp, 6) if tot_reads_bp else None,
        start_groups={str(s): dict(c) for s, c in sorted(grp.items())},
        alt_starts=alt_starts,
        reads_starting_in_alt_start_window=sum(sum(c.values()) for s, c in grp.items() if s in alt_starts),
    )
    bam.close()

with open("custom_view3_out.json", "w") as f:
    json.dump(summary, f, indent=1, default=str)
for name in summary:
    s = summary[name]
    print("=====", name)
    print(" wide-window(28190100-28190400) positions with non-consensus bases:", s["locus_positions_with_errors"])
    print(" total bp:", s["total_bp"], "err bp:", s["total_err"], "err rate:", s["err_rate"])
    print(" alt read 1-based starts:", s["alt_starts"])
    for st in s["alt_starts"]:
        print("   start", st, "->", s["start_groups"][str(st)])
    print(" total reads starting at those starts:", s["reads_starting_in_alt_start_window"])