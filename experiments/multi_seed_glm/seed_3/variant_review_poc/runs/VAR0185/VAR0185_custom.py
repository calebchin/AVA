import sys, os, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS = 72430046  # 1-based
chrom = "chr5"

def inspect(f, label):
    print(f"== {label} ==")
    fwd_alt_cycles, rev_alt_cycles = [], []
    ref_nm = []
    ref_cycles = []
    fwd_mism, rev_mism = [], []
    for read in f.fetch(chrom, POS-1, POS):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        try:
            seq = read.query_sequence
            qual = read.query_qualities
        except Exception:
            continue
        if seq is None:
            continue
        # find read offset corresponding to POS
        pairs = read.get_aligned_pairs(matches_only=False)
        off = None
        for p in pairs:
            if p[1] == POS-1 and p[0] is not None:
                off = p[0]
                break
        if off is None:
            continue
        base = seq[off]
        readlen = read.query_length
        cycle = off + 1
        dist_from_start = off
        dist_from_end = readlen - off - 1
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        strand = "+ " if not read.is_reverse else "- "
        if base == "A":
            if read.is_reverse:
                rev_alt_cycles.append((cycle, readlen, dist_from_start, dist_from_end, read.mapping_quality, qual[off] if qual else None))
            else:
                fwd_alt_cycles.append((cycle, readlen, dist_from_start, dist_from_end, read.mapping_quality, qual[off] if qual else None))
        elif base == "T":
            ref_nm.append(nm)
            ref_cycles.append((cycle, readlen, dist_from_start, dist_from_end))
            if read.is_reverse:
                rev_mism.append(nm)
            else:
                fwd_mism.append(nm)
    print("fwd ALT reads (cycle, readlen, dstart, dend, MQ, BQ):")
    for r in fwd_alt_cycles: print("  ", r)
    print("rev ALT reads:")
    for r in rev_alt_cycles: print("  ", r)
    if ref_nm:
        print(f"REF NM: n={len(ref_nm)} mean={statistics.mean(ref_nm):.2f} med={statistics.median(ref_nm)} max={max(ref_nm)}")
        print(f"REF cycle (mean/med): {statistics.mean([c[0] for c in ref_cycles]):.1f}/{statistics.median([c[0] for c in ref_cycles])}")
    return (fwd_alt_cycles, rev_alt_cycles, ref_nm)

t = bam_access.open_tumor()
inspect(t, "TUMOR")
n = bam_access.open_normal()
inspect(n, "NORMAL")