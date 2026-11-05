import sys
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 65909012
POS0 = POS1 - 1
lo, hi = POS0 - 150, POS0 + 150

def load(bam):
    return [a for a in bam.fetch(CHROM, lo, hi)
            if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)
            and a.query_sequence is not None]

bt = bam_access.open_tumor(); tr = load(bt); bt.close()
bn = bam_access.open_normal(); nr = load(bn); bn.close()

col = defaultdict(list)
for aln in tr + nr:
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi: col[rp].append(aln.query_sequence[qp].upper())
consensus = {}
for rp in range(lo, hi):
    b = col.get(rp, [])
    if len(b) < 10: consensus[rp] = None; continue
    c = Counter(b); t, n = c.most_common(1)[0]
    consensus[rp] = t if n >= 0.9 * len(b) else None

def locus_read(aln):
    rm = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    if POS0 not in rm: return None
    qp = rm[POS0]
    bqs = aln.query_qualities
    # mismatch count after the locus within this read, and min BQs after locus
    after_mism, after_bq = [], []
    for rp, p in rm.items():
        if rp > POS0:
            after_bq.append(int(bqs[p]))
            if consensus.get(rp) and aln.query_sequence[p].upper() != consensus[rp]:
                after_mism.append((rp - POS0, aln.query_sequence[p], int(bqs[p])))
    before_mism = 0
    for rp, p in rm.items():
        if rp < POS0:
            if consensus.get(rp) and aln.query_sequence[p].upper() != consensus[rp]:
                before_mism += 1
    return dict(name=aln.query_name, base=aln.query_sequence[qp].upper(),
                bq=int(bqs[qp]), mapq=int(aln.mapping_quality), len=aln.query_length,
                qpos=qp, strand="-" if aln.is_reverse else "+", r1=aln.is_read1,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                readlen_len=len(rm), before_mism=before_mism, after_mism=after_mism,
                min_bq_after=min(after_bq) if after_bq else None)

det = []
for aln in tr:
    d = locus_read(aln)
    if d: det.append(d)

print("=== locus base vs qpos/bq: all tumor reads ===")
det.sort(key=lambda d: d["qpos"])
for d in det:
    junkflag = "JUNKTAIL" if len(d["after_mism"]) >= 1 else ""
    print(f" {d['base']} bq={d['bq']:2d} mq={d['mapq']} len={d['len']:3d} qpos={d['qpos']:2d}/{d['len']} "
          f"strand={d['strand']} r1={d['r1']} nm={d['nm']} before_mism={d['before_mism']} after={d['after_mism']} {junkflag}")

print("\n=== the G-at-+2 supporting reads ===")
for aln in tr:
    rm = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    if POS0 + 2 in rm and aln.query_sequence[rm[POS0+2]].upper() == "G":
        print(" ", aln.query_name, "locus base:", aln.query_sequence[rm[POS0]].upper(),
              "bq_locus:", int(aln.query_qualities[rm[POS0]]), "bq+2:", int(aln.query_qualities[rm[POS0+2]]),
              "nm:", int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
              "strand:", "-" if aln.is_reverse else "+")

print("\n=== T-calls among reads with locus bq<30 vs bq>=30 ===")
for lo_b, hi_b in [(0, 29), (30, 42)]:
    sel = [d for d in det if lo_b <= d["bq"] <= hi_b]
    print(f"  bq {lo_b}-{hi_b}: n={len(sel)} t calls={sum(1 for d in sel if d['base']=='T')} "
          f"junky_after>=1={sum(1 for d in sel if len(d['after_mism'])>=1)}")

print("\n=== normal locus reads ===")
dn = []
for aln in nr:
    d = locus_read(aln)
    if d:
        dn.append(d)
        if d["base"] == "T":
            print("  NORMAL T read:", d)
print("normal total at locus:", len(dn), "min bq:", min(d["bq"] for d in dn), "t count:", sum(1 for d in dn if d['base']=='T'))
