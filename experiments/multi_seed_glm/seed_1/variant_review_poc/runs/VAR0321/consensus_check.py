import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 10735797 - 1
WIN = 60

def consensus(bam, ignore_overlaps):
    cols = {}
    frags = defaultdict(set)
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=ignore_overlaps):
        off = col.reference_pos - POS0
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            c[aln.query_sequence[q].upper()] += 1
        cols[off] = c
    return cols

def frag_starts(bam):
    """alt-read fragment structure: (start, mate_start, strand) combos + duplex support."""
    combos = []
    for read in bam.fetch(CHROM, POS0 - 5, POS0 + 5 + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        # find base at pos0
        qpos = None
        for rp, qp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = read.query_sequence[qpos].upper()
        combos.append((base, read.reference_start, read.next_reference_start,
                       "-" if read.is_reverse else "+", read.query_name))
    return combos

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    c = consensus(bam, ignore_overlaps=True)
    diffs = []
    for off in range(-WIN, WIN + 1):
        cc = c.get(off, Counter())
        tot = sum(cc.values())
        if tot:
            top, n = cc.most_common(1)[0]
            diffs.append((off, top, n, tot))
    print(label, "consensus windows computed")
    with open(f"{label.lower()}_consensus.json", "w") as fh:
        json.dump({str(off): dict(cc) for off, cc in c.items()}, fh)
    combos = frag_starts(bam)
    alt = [x for x in combos if x[0] == "T"]
    ref = [x for x in combos if x[0] == "A"]
    other = [x for x in combos if x[0] not in ("T", "A")]
    print(f"  raw-fragment view: ref={len(ref)} alt={len(alt)} other={len(other)}")
    if alt:
        starts = Counter(x[1] for x in alt)
        both = sum(1 for s in starts.values() if s >= 1)
        # duplex: same start with different strands
        per_start = defaultdict(Counter)
        for _, st_, ms_, strand, _ in alt:
            per_start[st_][strand] += 1
        duplex = sum(1 for s in per_start.values() if len(s) == 2)
        print(f"  alt distinct fragment starts={len(starts)}, starts with both strands={duplex}")
        # overlapping mates (same start + same mate) double-count?
        combo_counts = Counter((x[1], x[2]) for x in alt)
        stacked = sum(1 for v in combo_counts.values() if v > 1)
        print(f"  alt (start,mate) combos={len(combo_counts)}, combos with >1 read={stacked}")
    if ref:
        for r in ref:
            print("  REF read:", r)
    bam.close()