import sys
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1
lo, hi = POS0 - 150, POS0 + 150

def load(bam):
    out = []
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        if aln.query_sequence is None: continue
        out.append(aln)
    return out

bt = bam_access.open_tumor(); tr = load(bt); bt.close()
bn = bam_access.open_normal(); nr = load(bn); bn.close()

col = defaultdict(list)
for aln in tr + nr:
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi:
            col[rp].append(aln.query_sequence[qp].upper())
consensus = {}
for rp in range(lo, hi):
    b = col.get(rp, [])
    if len(b) < 10:
        consensus[rp] = None; continue
    c = Counter(b); t, n = c.most_common(1)[0]
    consensus[rp] = t if n >= 0.9 * len(b) else None
C = "".join(consensus.get(rp, "N") for rp in range(lo, hi))
print("consensus len", len(C), "locus at index", POS0 - lo)

# simple NW global alignment of read against consensus window (match 2, mismatch -3, open -5, ext -1)
def nw(read, ref):
    G, M, O, E = 2, -3, -5, -1
    n, m = len(read), len(ref)
    # matrices of best score ending in: match state, gap in ref (read continues), gap in read
    NEG = -10**9
    S = [[NEG]*(m+1) for _ in range(n+1)]
    tr = [[None]*(m+1) for _ in range(n+1)]  # 'D' diag(match/mism), 'U' gap in ref, 'L' gap in read
    for i in range(n+1): pass
    # init
    for j in range(m+1):
        S[0][j] = O + (j-1)*E if j > 0 else 0
        tr[0][j] = 'L'
    for i in range(1, n+1):
        S[i][0] = O + (i-1)*E
        tr[i][0] = 'U'
    for i in range(1, n+1):
        for j in range(1, m+1):
            d = S[i-1][j-1] + (G if read[i-1] == ref[j-1] else M)
            u = S[i-1][j] + (O if tr[i-1][j] != 'U' else E)   # consume read base -> gap in ref
            l = S[i][j-1] + (O if tr[i][j-1] != 'L' else E)   # consume ref base -> gap in read
            best = max(d, u, l)
            S[i][j] = best
            tr[i][j] = 'D' if best == d else ('U' if u >= l else 'L')
    # traceback
    i, j = n, m
    path = []
    while i > 0 or j > 0:
        t = tr[i][j]
        if t == 'D': path.append((i-1, j-1)); i -= 1; j -= 1
        elif t == 'U': path.append((i-1, None)); i -= 1
        else: path.append((None, j-1)); j -= 1
    path.reverse()
    return path, S[n][m]

locus_ci = POS0 - lo
print("\n=== re-alignment of ALT reads to consensus (NM allowed gaps) ===")
results = []
for aln in tr:
    rm = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    if POS0 not in rm or aln.query_sequence[rm[POS0]].upper() != ALT: continue
    read = aln.query_sequence
    path, score = nw(read, C)
    # find consensus index aligned to the read base that the BAM called at the locus
    # (qpos rm[POS0]): find path entry with read idx == rm[POS0]
    cmap = dict(path)   # read_idx -> ref_idx
    ci = cmap.get(rm[POS0])
    mism = sum(1 for i, j in path if (i is not None and j is not None) and read[i].upper() != C[j])
    gaps = sum(1 for i, j in path if j is None or i is None)
    print(f"  {aln.query_name}: NW-mismatch={mism} gaps={gaps} score={score}")
    print(f"    read base at locus qpos {rm[POS0]} aligns to consensus ref index {ci} (= consensus base {C[ci] if ci is not None else None}); locus consensus={C[locus_ci]}")
    # show alignment +-12 around locus: read vs consensus path
    out = []
    for i, j in path:
        if j is not None and locus_ci - 15 <= j <= locus_ci + 15:
            out.append((j - locus_ci, read[i].upper() if i is not None else '-', C[j]))
    print("    local path (off, read, cons):", out)
    print("    mism list (off vs original ref coords):",
          [((j - locus_ci), read[i].upper(), C[j]) for i, j in path if j is not None and read[i].upper() != C[j]])
    results.append((aln.query_name, mism, gaps))

print("\n=== same NW check for a few REF reads as control ===")
import itertools
done = 0
for aln in tr:
    rm = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    if POS0 not in rm or aln.query_sequence[rm[POS0]].upper() != "A": continue
    read = aln.query_sequence
    path, score = nw(read, C)
    cmap = dict(path)
    mism = sum(1 for i, j in path if (i is not None and j is not None) and read[i].upper() != C[j])
    gaps = sum(1 for i, j in path if j is None or i is None)
    ci = cmap.get(rm[POS0])
    if done < 5:
        print(f"  REF {aln.query_name}: NW-mismatch={mism} gaps={gaps} locus->cons={ci} (cons base {C[ci] if ci is not None else None})")
        done += 1
