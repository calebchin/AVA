#!/usr/bin/env python
"""Custom read-level context view for VAR0326 chr7:115563236 C>T.

Scratch analysis (my own copy/work, per instructions): uses bam_access to open
the two alignment files and dump per-read context the stock extractor does not:
 - the single alt read's local sequence vs reference (mismatch map +-30bp)
 - NM / mismatch burden among ALL reads at the site (is NM=2 baseline?)
 - expected T-error count from base qualities (Poisson context for 1 alt read)
 - fragment start / mate info for the alt read
"""
import sys, os, math
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 115563236, "C", "T"
POS0 = POS1 - 1
WIN = 40

def refseq(bam, start0, end0):
    # build local reference from consensus impossible; use pysam if a fasta is not
    # attached -> fall back: reconstruct reference from the most common base per column
    # among high-MQ reads (local reference proxy)
    return None

def local_reference(bam, start0, end0):
    cols = []
    pit = bam.pileup(CHROM, start0, end0, truncate=False, stepper="nofilter",
                     max_depth=1000000, min_base_quality=0)
    d = {}
    for col in pit:
        base_counts = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.mapping_quality < 20 or a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            base_counts[b] = base_counts.get(b, 0) + 1
        best = max(base_counts.items(), key=lambda kv: kv[1])[0] if base_counts else "N"
        d[col.reference_pos] = best
    return d

def main(sample, bam):
    print(f"===== {sample} =====")
    start0, end0 = POS0 - WIN, POS1 + WIN
    locref = local_reference(bam, start0, end0)
    print("local ref proxy at site:", locref.get(POS0))

    reads = list(bam.fetch(CHROM, POS0, POS1 + 1))
    alt_reads, nm_hist, err_t = [], {}, 0.0
    for a in reads:
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_unmapped:
            continue
        if a.mapping_quality < 20:
            continue
        # find query offset of POS0
        qp = None
        for op, l in (a.cigartuples or []):
            pass
        # use get_aligned_pairs
        apos = None
        for p, r in a.get_aligned_pairs(matches_only=False):
            if r == POS0 and p is not None:
                apos = p
                break
        if apos is None:
            # deletion/skip at site
            nm_hist[a.get_tag("NM")] = nm_hist.get(a.get_tag("NM"), 0) + 1
            continue
        q = a.query_sequence
        qual = a.query_qualities
        base = q[apos].upper()
        bq = int(qual[apos])
        e = 10 ** (-bq / 10.0) / 3.0  # P(this specific wrong base = T, 3 wrong bases)
        err_t += e
        nm = a.get_tag("NM")
        nm_hist[nm] = nm_hist.get(nm, 0) + 1
        if base == ALT:
            # mismatch map +-30 around site for this read
            mism = []
            for p2, r2 in a.get_aligned_pairs(matches_only=False):
                if p2 is None or r2 is None:
                    continue
                if abs(r2 - POS0) > 30:
                    continue
                rb = locref.get(r2)
                qb = q[p2].upper()
                if rb and qb != rb:
                    mism.append((r2 - POS0, qb, rb, int(qual[p2])))
            alt_reads.append(dict(
                name=a.query_name, strand="-" if a.is_reverse else "+", bq=bq,
                mq=a.mapping_quality, nm=nm, apos=apos, read_len=len(q),
                start=a.reference_start, end=a.reference_end,
                frag_start=(a.reference_start if not a.is_reverse else a.next_reference_start),
                mism_within30=mism, cig=a.cigarstring,
                mate=a.next_reference_start, proper=a.is_proper_pair))
    print("NM histogram (high-MQ primary reads):", dict(sorted(nm_hist.items())))
    print("expected #T-errors from BQ (sum over reads P->T): %.4f" % err_t)
    print("alt reads:", len(alt_reads))
    for r in alt_reads:
        print("  ", r)

main("tumor", bam_access.open_tumor())
main("normal", bam_access.open_normal())