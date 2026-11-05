import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS, REF, ALT = "chr4", 3410974, "C", "T"
idx = POS - 1

fh = open_tumor()
reads = []
for r in fh.fetch(CHROM, POS - 41, POS + 40):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.query_sequence is None or r.reference_end is None or r.reference_start is None:
        continue
    reads.append(r)

# consensus from reads at each position in a +/-40 window (uses ref strand of evidence only)
win_start = POS - 41
win_end = POS + 40
consensus = {}
for p in range(win_start, win_end + 1):
    bases = collections.Counter()
    for r in reads:
        gpos = r.get_reference_positions()
        # binary search
        import bisect
        i = bisect.bisect_left(gpos, p)
        if i < len(gpos) and gpos[i] == p:
            q = r.query_sequence[i]
            qq = r.query_qualities[i]
            if qq > 20:
                bases[q] += 1
    if bases:
        consensus[p] = bases.most_common(1)[0][0]

# for each alt read, list mismatch positions vs consensus
print(f"alt reads: {sum(1 for r in reads if r.query_sequence is not None and len(r.get_reference_positions())>0 and bisect.bisect_left(r.get_reference_positions(), idx) < len(r.get_reference_positions()) and r.get_reference_positions()[bisect.bisect_left(r.get_reference_positions(), idx)]==idx and r.query_sequence[bisect.bisect_left(r.get_reference_positions(), idx)]==ALT)}")
for r in reads:
    gpos = r.get_reference_positions()
    import bisect
    i = bisect.bisect_left(gpos, idx)
    if i >= len(gpos) or gpos[i] != idx:
        continue
    if r.query_sequence[i] != ALT:
        continue
    mism = []
    for j, gp in enumerate(gpos):
        b = r.query_sequence[j]
        bq = r.query_qualities[j]
        c = consensus.get(gp)
        if c is not None and b != c:
            mism.append((gp, b, c, bq))
    strand = "+" if not r.is_reverse else "-"
    first = r.query_alignment_start
    print(f"read {r.query_name} strand={strand} start={r.reference_start} len={r.infer_query_length()} site_offset_in_read={i} mismatches_vs_consensus={mism}")
fh.close()