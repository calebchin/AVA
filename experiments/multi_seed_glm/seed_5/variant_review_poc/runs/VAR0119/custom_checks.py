"""Custom read-level checks for VAR0119 chr5:161359373 A>T.
Uses the shared read-only bam_access helper to look at details the stock
extractor does not report: full alignment/mismatch strings of the alt reads,
context base composition, strand distribution of ref reads, and mismatch
patterns across all reads at the locus (motif / damage-artifact screen).
"""
import sys
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr5"
POS0 = 161359373 - 1  # 0-based


def mdz_tag(read):
    return read.get_tag("MD") if read.has_tag("MD") else None


def describe(read, pos0):
    mism = []
    seq = read.query_sequence
    qual = read.query_qualities
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            b = seq[qp]
            q = qual[qp]
            d = "ALT" if b != "A" else "ref"
            mism.append((b, q, d))
    # other mismatches on this read (from MD tag)
    md = mdz_tag(read)
    return md, mism


def inspect(handle, label):
    print(f"=== {label} ===")
    counts = collections.Counter()
    other = []
    alts = []
    fwd = 0
    rev = 0
    window_err = collections.Counter()  # position -> alt-like mismatches in +/- 10bp window
    for read in handle.fetch(CHROM, POS0 - 100, POS0 + 100):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if not (read.reference_start <= POS0 < read.reference_end):
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        # base at position
        qp = POS0 - read.reference_start
        # need alignment-aware index; use get_aligned_pairs
        base = None
        q = None
        for p, r in read.get_aligned_pairs(matches_only=True):
            if r == POS0:
                base = seq[p]
                q = qual[p]
                break
        if base is None:
            continue
        counts[base] += 1
        if read.is_reverse:
            rev += 1
        else:
            fwd += 1
        if base == "T":
            md, _ = describe(read, POS0)
            alts.append({
                "qname": read.query_name,
                "strand": "-" if read.is_reverse else "+",
                "bq": q,
                "mapq": read.mapping_quality,
                "start": read.reference_start + 1,
                "end": read.reference_end,
                "cigar": read.cigarstring,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "md": md,
                "len": read.query_length,
            })
        elif base not in "A":
            alts.append({"qname": read.query_name, "strand": "-" if read.is_reverse else "+",
                         "bq": q, "mapq": read.mapping_quality, "base": base})
        # tally mismatches (positions where read base differs from expected A) in window
        for p, r in read.get_aligned_pairs(matches_only=True):
            if abs(r - POS0) <= 10 and seq[p] != "A":
                window_err[r - POS0] += 1
    print(f"depth(cov)={counts} fwd={fwd} rev={rev}")
    print(f"alt-like reads: {len(alts)}")
    for a in alts:
        print("  ", a)
    print(f"non-A mismatches in +-10bp window (offset:count): {dict(sorted(window_err.items()))}")


inspect(open_tumor(), "TUMOR")
inspect(open_normal(), "NORMAL")