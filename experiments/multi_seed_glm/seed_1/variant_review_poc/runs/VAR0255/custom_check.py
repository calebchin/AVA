"""Custom read-level checks for VAR0255 chr7:151467026 G>A.
Uses shared bam_access helper (read-only). Uses -I-safe absolute imports.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")

from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 151467026, "G", "A"  # 1-based
IDX = POS - 1  # 0-based


def collect(fh, label):
    reads = [r for r in fh.fetch(CHROM, IDX, IDX + 1) if not r.is_unmapped]
    alt_rows = []
    ref_strands = {"fwd": 0, "rev": 0}
    ref_read1 = ref_read2 = 0
    alt_read1 = alt_read2 = 0
    ref_start_dist = []
    for r in reads:
        seq = r.query_sequence
        qua = r.query_qualities
        base = None
        bq = None
        refpos_to_idx = {p: q for q, p in r.get_aligned_pairs() if p is not None}
        if IDX in refpos_to_idx:
            qi = refpos_to_idx[IDX]
            if qi is not None and qi < len(seq):
                base = seq[qi].upper()
                bq = qua[qi]
        if base is None:
            continue
        # which end of the read is the base near?
        span = r.reference_end - r.reference_start
        d_start = IDX - r.reference_start
        d_end = r.reference_end - 1 - IDX
        strand = "rev" if r.is_reverse else "fwd"
        read1 = bool(r.is_read1)
        if base == ALT:
            alt_rows.append({
                "strand": strand,
                "read1": read1,
                "bq": int(bq),
                "mapq": int(r.mapping_quality),
                "ref_start": r.reference_start + 1,
                "ref_end": r.reference_end,
                "span": span,
                "dist_to_start": d_start,
                "dist_to_end": d_end,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "qname": r.query_name,
            })
            if read1:
                alt_read1 += 1
            else:
                alt_read2 += 1
        elif base == REF:
            ref_strands[strand] += 1
            if read1:
                ref_read1 += 1
            else:
                ref_read2 += 1
            ref_start_dist.append(d_start)
    print(f"== {label} ==")
    print("ref strand fwd/rev:", ref_strands["fwd"], ref_strands["rev"],
          "| ref read1/read2:", ref_read1, ref_read2)
    print(f"alt rows: {len(alt_rows)}")
    for row in sorted(alt_rows, key=lambda x: x["ref_start"]):
        print(row)
    if ref_start_dist:
        import statistics
        print("ref dist-to-read-start: min %d med %.1f max %d" % (
            min(ref_start_dist), statistics.median(ref_start_dist), max(ref_start_dist)))
    print()
    return alt_rows


t = open_tumor()
n = open_normal()
tum = collect(t, "TUMOR")
nor = collect(n, "NORMAL")

# neighbor context: base counts at +/- positions around locus in tumor
print("== TUMOR nearby-bases context (counts by read base at each ref pos) ==")
import collections
for p in range(POS - 5, POS + 6):
    i = p - 1
    c = collections.Counter()
    for r in t.fetch(CHROM, i, i + 1):
        if r.is_unmapped:
            continue
        refpos_to_idx = {pp: q for q, pp in r.get_aligned_pairs() if pp is not None}
        qi = refpos_to_idx.get(i)
        if qi is not None and qi < len(r.query_sequence):
            c[r.query_sequence[qi].upper()] += 1
    print(p, dict(c))