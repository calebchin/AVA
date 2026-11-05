import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 54594713, "G", "A"
p0 = POS - 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    alt_rows = []
    ref_q_all = []
    ref_q_by_offset = collections.defaultdict(list)
    for r in f.fetch(CHROM, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality < 1:
            continue
        seq = r.query_sequence
        bqs = r.query_qualities
        cig = re.findall(r"(\d+)([MIDNSHP=X])", r.cigarstring)
        ri = r.reference_start
        qi = 0
        off = None
        for n, op in cig:
            n = int(n)
            if op in "M=X":
                if ri <= p0 < ri + n:
                    off = qi + (p0 - ri)
                    break
                ri += n; qi += n
            elif op in "IS":
                qi += n
            elif op in "DN":
                ri += n
        if off is None or seq is None or bqs is None:
            continue
        b = seq[off].upper()
        q = bqs[off]
        if b == ALT:
            alt_rows.append((q, off, "fwd" if not r.is_reverse else "rev",
                             r.query_name, r.mapping_quality,
                             r.get_tag("NM") if r.has_tag("NM") else None,
                             r.reference_start, r.cigarstring))
        elif b == REF:
            ref_q_all.append(q)
            ref_q_by_offset[off].append(q)
    f.close()
    print(f"== {name} ==")
    print("alt reads (bq, read_offset, strand, name, MQ, NM, start, cigar):")
    for row in alt_rows:
        print("   ", row)
    n = len(ref_q_all)
    if n:
        mean = sum(ref_q_all) / n
        print(f"ref reads at this pos: {n}, ref base mean BQ={mean:.1f}, "
              f"frac ref BQ<20={sum(1 for q in ref_q_all if q<20)/n:.3f}")
    # what BQ do ref reads exhibit at the same read offsets where alt reads show the alt?
    for _, off, *_ in alt_rows:
        qs = ref_q_by_offset.get(off, [])
        print(f"   offset {off}: {len(qs)} ref reads, meanBQ={sum(qs)/len(qs) if qs else float('nan'):.1f}")