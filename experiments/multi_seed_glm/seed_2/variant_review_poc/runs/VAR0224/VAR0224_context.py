import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 94000842, "C", "A"
p0 = POS - 1

def context_and_neighbors(bam, sample, win=15):
    sub = collections.Counter()
    others = collections.Counter()
    start, end = p0 - win, p0 + win + 1
    for col in bam.pileup(CHROM, max(0,start), end, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        r = col.reference_pos
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            q = pr.alignment.query_sequence[pr.query_position]
            if r == p0:
                sub[(r - p0, q)] += 1
            elif q != pr.alignment.query_sequence and False:
                pass
            if r != p0:
                others[r] += 0  # placeholder
    return sub

for bam, name in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    # local sequence + neighbors: count non-reference bases near locus using first read's md-less info
    fetch = bam.fetch(CHROM, p0 - 200, p0 + 200)
    # derive reference from a read with high quality spanning each position
    refseq = {}
    for aln in fetch:
        seq = aln.query_sequence
        forqp = aln.get_reference_positions(full_length=True)
        for i, rp in enumerate(forqp):
            if rp is not None and (p0 - 15) <= rp <= (p0 + 15) and aln.query_qualities[i] >= 30:
                refseq.setdefault(rp, collections.Counter())[seq[i]] += 1
    consensus = "".join(sorted(refseq).pop(0) if False else refseq[r].most_common(1)[0][0] for r in sorted(refseq, key=lambda x: abs(x - p0))) if False else "".join(refseq[r].most_common(1)[0][0] for r in sorted(refseq))
    ctx_start = min(refseq)
    # neighbor mismatch counts (exclude locus itself), within +/-10bp
    bam.reset() if hasattr(bam, "reset") else None
    neigh = collections.Counter()
    for col in bam.pileup(CHROM, p0 - 10, p0 + 11, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=20, ignore_overlaps=False):
        r = col.reference_pos
        if r == p0 or r not in refseq:
            continue
        want = refseq[r].most_common(1)[0][0]
        mism = sum(1 for pr in col.pileups
                   if not pr.is_del and not pr.is_refskip and pr.alignment.query_sequence[pr.query_position] != want)
        if mism:
            neigh[r] = (mism, col.n, want)
    # pileup at the locus per strand
    locus = collections.Counter()
    for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            locus[(pr.alignment.query_sequence[pr.query_position], "+" if not pr.alignment.is_reverse else "-")] += 1
    print(f"== {name} ==")
    print("local consensus (+/-15bp, ref strand):", consensus)
    print("locus ref base == REF?", sorted(refseq).pop() is not None and refseq[p0].most_common(1)[0][0] == REF)
    print("locus by (base,strand):", dict(locus))
    print("neighbor mismatches (+/-10bp, BQ>=20):", {k - p0: v for k, v in sorted(neigh.items())})
    bam.close()
