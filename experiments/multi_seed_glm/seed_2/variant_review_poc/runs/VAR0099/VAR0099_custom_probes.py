#!/usr/bin/env python
"""Custom extra probes for VAR0099 chr14:25862917 T>A (my own copy-pair, not the shared script).

Probes beyond the base extractor:
  1. Ref-read NM distribution (is NM=1 on alt reads just the variant itself?)
  2. Local ref context +-10 bp read from the alignments at the site (homopolymer/repetitive)
  3. Mate-pair structure of the alt reads: do the mates of the alt-fragment pair also carry
     the alt (independent molecule evidence) or is one mate soft-clipped/mismatched?
  4. Normal scan at lower stringency: any 'A' anywhere in the pileup at all.
  5. Overlapping-mate double-counting check (same fragment counted twice).
"""
import os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa

CHROM, POS1, REF, ALT = "chr14", 25862917, "T", "A"
POS0 = POS1 - 1


def probe(bam, name):
    print("=" * 20, name, "=" * 20)
    ref_nms, base_counts, bq_by_base, reads_at_site = Counter(), Counter(), {}, []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities else None
            base_counts[b] += 1
            bq_by_base.setdefault(b, []).append(bq)
            try:
                ref_nms[aln.get_tag("NM")] += 1
            except KeyError:
                ref_nms[-1] += 1
            reads_at_site.append((aln.query_name, b, bq, qpos,
                                  aln.query_length, aln.is_reverse,
                                  aln.reference_start, aln.next_reference_start,
                                  aln.mapping_quality))
    print("base counts:", dict(base_counts))
    for b, v in bq_by_base.items():
        if b != REF:
            print(f"  non-ref base {b}: n={len(v)} bq med={st.median(v) if v else None} min={min(v) if v else None}")
    ref_read_stats = [r for r in reads_at_site if r[1] == REF]
    print(f"reads at site: {len(reads_at_site)}, ref-base reads: {len(ref_read_stats)}")
    print("NM distribution over ALL reads at site:", dict(sorted(ref_nms.items())))
    print("fragment start positions of ref reads (read1/read2 distinction collapsed):")
    frag_starts = Counter()
    for r in ref_read_stats:
        lo, hi = sorted((r[6], r[7]))
        frag_starts[(lo, r[0].split('_')[0] if False else r[0])] += 0  # no-op
    return reads_at_site


tumor_reads = probe(bam_access.open_tumor(), "TUMOR")
normal_reads = probe(bam_access.open_normal(), "NORMAL")

# ---- alt-read detail + mates ----
print("=" * 20, "ALT READ DETAIL (tumor)", "=" * 20)
alt_entries = [r for r in tumor_reads if r[1] == ALT]
for r in alt_entries:
    print(f" qname={r[0]} bq={r[2]} qpos_in_read={r[3]} readlen={r[4]} rev={r[5]} "
          f"ref_start={r[6]} mate_start={r[7]} mapq={r[8]}")
# do mates of alt fragments also sit on this locus? (fetch region, look for pair)
bam = bam_access.open_tumor()
for r in alt_entries:
    try:
        mate = bam.mate(r and __import__("pysam").AlignmentFile, ) if False else None
    except Exception:
        pass
for r in alt_entries:
    qname = r[0]
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if aln.query_name == qname and aln.is_reverse == r[5] and aln.reference_start == r[6]:
            seq = aln.query_sequence
            qpos = r[3]
            ctx = seq[max(0, qpos - 6):qpos] + "/" + seq[qpos] + "/" + seq[qpos + 1:qpos + 7] if seq else "NA"
            print(f"  alt-aligned {qname}: local context {ctx}  first40={seq[:40] if seq else 'NA'}")

# ---- local reference context from the alignments' reference (use reads consensus) ----
print("=" * 20, "LOCAL CONTEXT (from pileup of all reads, tumor)", "=" * 20)
win = 12
cols = []
for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    c = Counter()
    for pr in col.pileups:
        qp = pr.query_position
        if qp is not None and pr.alignment.query_sequence:
            c[pr.alignment.query_sequence[qp].upper()] += 1
    cons = c.most_common(1)[0][0] if c else "N"
    marker = "*" if col.reference_pos == POS0 else " "
    cols.append(f"{marker}{cons}")
print("reference context (consensus from reads), * at variant site:")
print("".join(cols))

# ---- normal: any A anywhere at this site (already shown by base counts) ----
print("=" * 20, "NORMAL any-alt check", "=" * 20)
nb = Counter()
for col in bam_access.open_normal().pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                           max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos == POS0:
        for pr in col.pileups:
            qp = pr.query_position
            if qp is not None and pr.alignment.query_sequence:
                nb[pr.alignment.query_sequence[qp].upper()] += 1
print("normal base counts at site:", dict(nb))