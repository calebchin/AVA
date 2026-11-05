#!/usr/bin/env python
"""Custom read-level check for VAR0084 chr8:118641804 G>T (copy of shared extractor harness ideas; modified).

Additional features computed here (not in the shared script):
  1. Reference-flank context: 20 bp around the locus from a long alt-overlapping read.
  2. Per-read mismatch positions across a +/-60 bp window around the locus for ALL
     tumor reads and ALL normal reads -> measures whether mismatches (esp. T at
     this spot) cluster locally (a local-error / misalignment hotspot) or are
     confined to this single site.
  3. Homopolymer / repeat context at the locus.
  4. Alt read cycle position along the read (not just distance from end).
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr8", 118641804, "G", "T"
POS0 = POS - 1  # 0-based
WIN = 60

def main():
    tj = {"alt_reads_mismatch_positions": [], "window_mismatch_counts": collections.Counter(),
          "alt_read_cycle_positions": [], "n_overlapping": 0}
    nj = {"alt_reads": 0, "window_mismatch_counts": collections.Counter(), "n_overlapping": 0}
    context = None

    for sample, acc, bucket in (("tumor", open_tumor(), tj), ("normal", open_normal(), nj)):
        for read in acc.fetch(CHROM, POS0 - WIN, POS0 + WIN):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate and sample == "normal":
                pass
            if read.reference_start == -1:
                continue
            if not (read.reference_start <= POS0 < read.reference_end):
                continue
            bucket["n_overlapping"] += 1
            seq = read.query_sequence
            if seq is None:
                continue
            qual = read.query_qualities
            # get aligned pairs to find mismatch positions in window
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if abs(rp - POS0) > WIN:
                    continue
                b = qp  # query index into seq (0-based, includes soft clips)
                try:
                    qbase = seq[b].upper()
                    qqual = qual[b] if qual is not None else -1
                except Exception:
                    continue
                if rp == POS0:
                    if qbase == ALT:
                        if sample == "tumor":
                            if read.flag & (0x400 | 0x100 | 0x800) == 0:
                                tj["alt_reads_mismatch_positions"].append((read.query_name, qqual))
                                tj["alt_read_cycle_positions"].append(qp - read.query_alignment_start)
                        else:
                            nj["alt_reads"] += 1
                elif qqual >= 30 and qbase != "N":
                    bucket.setdefault("per_offset_bases", {}).setdefault(rp - POS0, []).append(qbase)

    # context from a tumor read window
    for read in open_tumor().fetch(CHROM, POS0 - WIN, POS0 + WIN):
        if read.reference_start <= POS0 - 25 and read.reference_end >= POS0 + 25 and not read.is_unmapped:
            i = POS0 - read.reference_start
            context = read.query_sequence[i-20:i+21].upper()
            break

    print("alt reads (query_name, baseq) tumor:", tj["alt_reads_mismatch_positions"])
    print("normal alt reads:", nj["alt_reads"])
    print("tumor overlapping reads:", tj["n_overlapping"], "normal overlapping:", nj["n_overlapping"])
    print("tumor alt cycle positions (from read start):", sorted(tj["alt_read_cycle_positions"]))
    tt = tj.get("per_offset_bases", {})
    mism = {}
    for off, bases in sorted(tt.items()):
        c = collections.Counter(bases)
        refb, nref = c.most_common(1)[0]
        mism[off] = len(bases) - nref
    print("tumor per-offset mismatch counts (deviating from local consensus):")
    for off in sorted(mism, key=lambda o: abs(o))[:20]:
        cov = len(tt[off])
        print(f"  offset {off:+d}: {mism[off]}/{cov} non-consensus")
    spike = {o: c for o, c in mism.items() if abs(o) <= 30 and c > 5}
    print("tumor offsets within +/-30 with >5 non-consensus reads:", spike)
    nt = nj.get("per_offset_bases", {})
    nmis = {}
    for off, bases in sorted(nt.items()):
        c = collections.Counter(bases)
        refb, nref = c.most_common(1)[0]
        nmis[off] = len(bases) - nref
    print("normal offsets within +/-30 with >5 non-consensus reads:",
          {o: c for o, c in nmis.items() if abs(o) <= 30 and c > 5})
    print("normal alt reads (T at locus):", nj["alt_reads"])
    print("context +/-20bp:", context)
    # homopolymer check
    import re
    if context:
        m = re.search(r"((.)\2{3,})", context[15:26])
        print("homopolymer >=4 within center span:", bool(m), m.group(1) if m else None)

if __name__ == "__main__":
    main()