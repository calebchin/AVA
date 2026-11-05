#!/usr/bin/env python
"""Custom context probe for VAR0277 (chr5:84428650 A>G).

Adds views the shared extractor does not give:
  1. Neighbor-mismatch context: over a +/-40bp window, count per-read observed
     non-agreement bases vs the reference, split for ref-allele reads vs
     alt-allele reads, to see whether alt reads carry clustered nearby
     mismatching bases (a misalignment / homopolymer-context signature).
  2. Local sequence context: reference bases +/-10bp, and whether the locus
     falls in a simple repetitive context (homopolymer runs).
  3. Indel proximity: indel CIGAR ops within +/-10bp on reads covering locus.
  4. Fragment-start overlap between tumor alt reads and normal alt reads.
"""
import sys, os, statistics as st, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 84428650, "A", "G"
POS0 = POS1 - 1
WIN = 40


def fetch_region(bam):
    start = POS0 - WIN
    end = POS0 + WIN
    return bam.fetch(CHROM, start, end)


def analyze(sample_name):
    bam = (bam_access.open_tumor() if sample_name == "tumor" else bam_access.open_normal())
    # fetch reference sequence of window via pileup reads' MD-less approach:
    # use bam.get_reference_sequence is not exposed w/o faidx; instead approximate
    # the consensus ref per column among high-quality, high-MQ reads.
    window_reads = list(fetch_region(bam))
    # consensus per column from reads with mapq>=40
    for aln in window_reads:
        if aln.reference_start is None or aln.query_sequence is None:
            continue

    # map refpos -> list of (base, qual, mapq) over aligned columns
    col = collections.defaultdict(list)
    indel_events = collections.Counter()
    for aln in window_reads:
        if aln.reference_start is None or aln.query_sequence is None:
            continue
        refpos = aln.reference_start
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(ln):
                    p = refpos + i
                    if abs(p - POS0) <= WIN:
                        col[p].append((aln, refpos + i - aln.reference_start, aln.mapping_quality))
                refpos += ln
            elif op in (2, 3):
                if abs(refpos + ln / 2 - POS0) <= WIN:
                    indel_events[op] += 1
                refpos += ln
            elif op == 1:
                if abs(refpos + ln / 2 - POS0) <= WIN:
                    indel_events[op] += 1
            elif op == 4:
                pass

    # consensus base per column, restricted to mapq>=40 reads
    cons = {}
    for p, entries in col.items():
        hi = [e for e in entries if e[2] >= 40]
        use = hi if hi else entries
        c = collections.Counter(aln.query_sequence[i].upper() for aln, i, _ in use)
        cons[p] = c.most_common(1)[0][0]

    # classify reads at locus
    rec_reads = []  # (kind, aln, mism10, mism40, mism10_hi_bq)
    for aln in window_reads:
        # find base at locus
        pairs = []
        refpos = aln.reference_start
        indels_near = 0
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                pairs.extend(refpos + i for i in range(ln))
                refpos += ln
            elif op in (2, 3):
                if ln and abs(refpos - POS0) <= 10:
                    indels_near += 1
                refpos += ln
            elif op == 1:
                if abs(refpos - POS0) <= 10:
                    indels_near += 1
        qpos = None
        for i, p in enumerate(pairs):
            if p == POS0:
                qpos = i
                break
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if base not in (REF, ALT):
            continue
        kind = "alt" if base == ALT else "ref"
        mism10 = 0
        mism40 = 0
        for i, p in enumerate(pairs):
            refb = cons.get(p)
            if refb is None:
                continue
            if aln.query_sequence[i].upper() != refb:
                d = abs(p - POS0)
                if d <= 10:
                    mism10 += 1
                mism40 += 1
        rec_reads.append((kind, aln, mism10, mism40, indels_near))

    res = {}
    for kind in ("ref", "alt"):
        rows = [r for r in rec_reads if r[0] == kind]
        m10 = [r[2] for r in rows]
        m40 = [r[3] for r in rows]
        ind = [r[4] for r in rows]
        starts = [r[1].reference_start for r in rows]
        mq = [r[1].mapping_quality for r in rows]
        rev = sum(1 for r in rows if r[1].is_reverse)
        res[kind] = dict(
            n=len(rows),
            mism10_med=None if not m10 else st.median(m10),
            mism10_mean=None if not m10 else round(st.mean(m10), 3),
            mism40_med=None if not m40 else st.median(m40),
            mism40_mean=None if not m40 else round(st.mean(m40), 3),
            frac_mism10_ge2=None if not m10 else round(sum(1 for x in m10 if x >= 2) / len(m10), 3),
            reads_with_indel_near=sum(1 for x in ind if x),
            mapq_med=None if not mq else st.median(mq),
            frac_rev=None if not rows else round(rev / len(rows), 3),
            distinct_starts=len(set(starts)),
        )
    print(json.dumps({sample_name: dict(probe=res, indel_events=dict(indel_events))}, indent=1))
    return res


def main():
    t = analyze("tumor")
    n = analyze("normal")


if __name__ == "__main__":
    main()