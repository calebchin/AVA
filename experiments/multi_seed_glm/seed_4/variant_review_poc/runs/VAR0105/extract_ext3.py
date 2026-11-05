import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1
lo, hi = POS0 - 80, POS0 + 80   # reference window for consensus

def load(bam):
    reads = []
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        if aln.query_sequence is None: continue
        refmap = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
        if not (refmap.get(POS0) is not None or (aln.reference_start <= POS0 < aln.reference_end)):
            continue
        reads.append(aln)
    return reads

bt = bam_access.open_tumor(); tr = load(bt); bt.close()
bn = bam_access.open_normal(); nr = load(bn); bn.close()

# build reference-position consensus from ALL tumor+normal reads (excludes nothing else)
colbases = defaultdict(list)
for aln in tr + nr:
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi:
            colbases[rp].append((aln.query_sequence[qp].upper(), int(aln.query_qualities[qp]) if aln.query_qualities else 0))

consensus = {}
for rp in range(lo, hi):
    bases = colbases.get(rp, [])
    if len(bases) < 10:
        consensus[rp] = None; continue
    c = Counter(b for b, q in bases)
    b, n = c.most_common(1)[0]
    consensus[rp] = b if n >= 0.9 * len(bases) else None

print("consensus 80bp window (POS0-80..+79), locus at index 80:")
s = "".join(consensus.get(rp, "?") or "?" for rp in range(lo, hi))
print(s)
print("marker ^ at locus index:", s.find("^") if "^" in s else POS0-lo)

# per-read details: full-length mismatches vs consensus, BQ-weighted
def read_detail(aln):
    refmap = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
    qpos_locus = refmap.get(POS0)
    mism = []
    for rp, qp in sorted(refmap.items()):
        cb = consensus.get(rp)
        if cb is None: continue
        b = aln.query_sequence[qp].upper()
        bq = int(aln.query_qualities[qp]) if aln.query_qualities else 0
        if b != cb and rp != POS0:
            mism.append((rp - POS0, b, cb, bq))
    try: nm = int(aln.get_tag("NM"))
    except KeyError: nm = None
    return dict(name=aln.query_name, strand="-" if aln.is_reverse else "+",
                base=aln.query_sequence[qpos_locus].upper() if qpos_locus is not None else None,
                bq=(int(aln.query_qualities[qpos_locus]) if (qpos_locus is not None and aln.query_qualities) else None),
                mapq=int(aln.mapping_quality), len=aln.query_length,
                qpos=qpos_locus, nm=nm, is_r1=aln.is_read1, proper=aln.is_proper_pair,
                mism_full=mism, nm_vs_consensus=len(mism))

print("\n=== ALT reads vs local consensus ===")
for aln in tr:
    d = read_detail(aln)
    if d["base"] == ALT:
        print(d["name"], "strand", d["strand"], "locusBQ", d["bq"], "mq", d["mapq"], "len", d["len"], "qpos", d["qpos"], "nm", d["nm"])
        print("   full mismatches vs consensus(off, read, ref, bq):", d["mism_full"])

bad_ref = []
nbad = 0
for aln in tr:
    d = read_detail(aln)
    if d["base"] == REF:
        if d["nm_vs_consensus"] >= 3:
            nbad += 1
            if nbad <= 6:
                print("REF-with-junk:", d["name"], d["strand"], "mismvscons:", d["mism_full"][:6], "nm", d["nm"])

# mates of alt reads
bt2 = bam_access.open_tumor()
print("\n=== mates of alt reads ===")
for aln in tr:
    if aln.query_sequence and aln.reference_start <= POS0 < (aln.reference_end or 0):
        refmap = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
        if POS0 in refmap and aln.query_sequence[refmap[POS0]].upper() == ALT:
            try:
                m = next(bt2.mate(aln))
                print(" mate of", aln.query_name, "mate_mapq", m.mapping_quality, "mate_nm", (int(m.get_tag("NM")) if m.has_tag("NM") else None), "mate_strand", "-" if m.is_reverse else "+", "mate_refstart", m.reference_start, "mate_len", m.query_length, "mismatch_vs_cons", len([1 for rp, qp in {rp: qp for qp, rp in m.get_aligned_pairs(matches_only=True)}.items() if consensus.get(rp) and m.query_sequence[qp].upper() != consensus[rp]]) if m.query_sequence else None)
            except (ValueError, KeyError):
                print(" mate of", aln.query_name, "unmapped/unavailable")
bt2.close()
