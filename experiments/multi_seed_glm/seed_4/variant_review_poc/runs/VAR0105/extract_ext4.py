import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access, pysam

CHROM, POS1, REF, ALT = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1
lo, hi = POS0 - 100, POS0 + 100

def load(bam):
    out = []
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        if aln.query_sequence is None: continue
        out.append(aln)
    return out

def mate_of(bam, aln):
    try:
        return bam.mate(aln)
    except (ValueError, KeyError):
        return None

bt = bam_access.open_tumor(); tr = load(bt); bt.close()
bn = bam_access.open_normal(); nr = load(bn); bn.close()

# mate check for alt reads (pysam mate returns a segment directly)
bt2 = bam_access.open_tumor()
print("=== mates of alt reads (tumor) ===")
for aln in tr:
    rm = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    if POS0 in rm and aln.query_sequence[rm[POS0]].upper() == ALT:
        m = mate_of(bt2, aln)
        if m is None:
            print(" ", aln.query_name, "-> mate not retrievable"); continue
        mm = {rp: qp for qp, rp in m.get_aligned_pairs(matches_only=True)}
        # count mismatches of the MATE against tumor+normal consensus is skipped; report NM & BQ profile
        bqs = list(m.query_qualities or [])
        print(f"  mate of {aln.query_name}: strand={'-' if m.is_reverse else '+'} mapq={m.mapping_quality} "
              f"nm={'NA' if not m.has_tag('NM') else int(m.get_tag('NM'))} len={m.query_length} "
              f"bq10pctile={sorted(bqs)[len(bqs)//10] if bqs else None} start={m.reference_start}")
bt2.close()

# per-position alt-ish calls across the window in TUMOR: bases != consensus, with BQ
col = defaultdict(list)
for aln in tr:
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi:
            col[rp].append((aln, qp))

print("\n=== TUMOR per-position non-consensus count over +/-100bp (coverage>=15) ===")
rows = []
for rp in sorted(col):
    calls = col[rp]
    if len(calls) < 15: continue
    c = Counter(aln.query_sequence[qp].upper() for aln, qp in calls)
    b, n = c.most_common(1)[0]
    minor = [(t, k, [int(aln.query_qualities[qp]) for aln, qp in calls if aln.query_sequence[qp].upper() == t]) for t, k in c.items() if t != b]
    rows.append((rp - POS0, len(calls), b, minor))

# summary: positions with >=2 minor-support reads
for off, cov, b, minor in rows:
    for t, k, bqs in minor:
        if k >= 2:
            print(f"  offset {off:+4d} cov={cov} ref={b} altish={t} n={k} bqs={sorted(bqs)}")
print("counts of positions with >=2, ==3, >=4 altish support:",
      sum(1 for off, cov, b, minor in rows for t, k, bqs in minor if k == 2),
      sum(1 for off, cov, b, minor in rows for t, k, bqs in minor if k == 3),
      sum(1 for off, cov, b, minor in rows for t, k, bqs in minor if k >= 4))

print("\n=== NORMAL same analysis ===")
coln = defaultdict(list)
for aln in nr:
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi:
            coln[rp].append((aln, qp))
rn2 = []
for rp in sorted(coln):
    calls = coln[rp]
    if len(calls) < 15: continue
    c = Counter(aln.query_sequence[qp].upper() for aln, qp in calls)
    b, n = c.most_common(1)[0]
    minor = [(t, k) for t, k in c.items() if t != b] if t != b else []
    minor = [(t, k) for t, k in c.items() if t != b]
    if any(k >= 2 for t, k in minor):
        print(f"  offset {rp-POS0:+4d} cov={len(calls)} ref={b} minor={minor}")
