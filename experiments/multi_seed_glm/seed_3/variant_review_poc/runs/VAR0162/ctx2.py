import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
from collections import Counter

VPOS = 83388879  # 1-based
V0 = VPOS - 1

for name, fh in (('tumor', open_tumor()), ('normal', open_normal())):
    print("=== %s ===" % name)
    # consensus ref sequence over window from reads
    win_lo, win_hi = VPOS - 60, VPOS + 60
    refseq = {}
    depth_loq = {}  # per-position count of BQ<15 bases
    mism_by_read = []
    for col in fh.pileup("chr8", win_lo, win_hi, stepper='nofilter', min_base_quality=0, ignore_overlaps=False):
        rpos = col.reference_pos + 1
        base_counts = Counter()
        lowq = 0
        for pr in col.pileups:
            if pr.query_position is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            q = pr.alignment.query_qualities[pr.query_position]
            if q < 15:
                lowq += 1
            base_counts[(b, q)] += 1
            base_counts[b] += 1
        refseq[rpos] = base_counts.most_common(1)[0][0]
        depth_loq[rpos] = lowq
    print("consensus built for %d positions" % len(refseq))
    print("positions with >=3 low-BQ(<15) bases:", {p: n for p, n in depth_loq.items() if n >= 3})
    print("positions with any low-BQ(<15) bases:", {p: n for p, n in depth_loq.items() if n > 0})
    # per-read mismatches vs consensus over window
    nm = {}
    for aln in fh.fetch("chr8", win_lo, win_hi):
        if aln.is_secondary or aln.is_supplementary:
            continue
        rp = aln.get_reference_positions()
        mm = []
        for qi, r in enumerate(rp):
            if r is None or not (win_lo <= r < win_hi):
                continue
            rb = refseq.get(r + 1)
            if rb and aln.query_sequence[qi] != rb:
                mm.append((r + 1, aln.query_sequence[qi], rb, aln.query_qualities[qi]))
        nm[aln.query_name] = (aln.reference_start, '+' if not aln.is_reverse else '-',
                              len(mm), mm[:6])
    total = len(nm)
    with_mm = [x for x in nm.values() if x[2] > 0 and x[0] < V0 < x[0]]
    print("reads in window: %d ; reads with mismatches in window: %d" % (total, sum(1 for v in nm.values() if v[2] > 0)))
    alt_reads = [q for q, v in nm.items() if v[2] and any(m[0] == VPOS for m in v[3])]
    for k, (start, strand, c, mm) in sorted(nm.items(), key=lambda kv: -kv[1][2])[:12]:
        if c == 0:
            continue
        print("  %s %s start=%d nMM=%d %s" % (k[:16], strand, start + 1, c, mm))
    # count reads carrying T at VPOS
    t_reads = [aln for aln in fh.fetch("chr8", V0, V0 + 1)
               if not aln.is_secondary and not aln.is_supplementary]
    print("reads with non-C at site:", [(m[0], m[1], round(m[0]*0, 0)) for m in [(0, 0, 0)]] if False else "")
    cnt = Counter()
    for aln in fh.fetch("chr8", V0, V0 + 1):
        if aln.is_secondary or aln.is_supplementary:
            continue
        b = aln.query_sequence.count  # noop
    print()