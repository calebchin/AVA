import sys, os, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr19", 31034174
POSL = POS - 1  # 0-based

def qchar(q):
    return chr(33 + q) if q is not None else "?"

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("=" * 30, name)
    seqs = []
    for r in bam.fetch(CHROM, POSL, POS + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.seq is None:
            continue
        # reconstruct ref-relative? simpler: use read position mapping
        off = r.reference_start
        # find index in query of the position
        hp = r.get_reference_positions(full_length=False)
        # simpler approach: use aligned pairs
        tgt = None
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp == POSL and qp is not None:
                tgt = (qp, r.seq[qp], r.query_qualities[qp] if r.query_qualities else None)
        if tgt:
            qp, b, q = tgt
            quals = r.query_qualities
            # quality of bases +-5 around tgt within read
            lo, hi = max(0, qp - 5), min(len(r.seq), qp + 6)
            nq = [int(x) for x in quals[lo:hi]]
            # context sequence +-10 from read seq
            ctx = r.seq[max(0, qp-10):qp] + "[" + b + "]" + r.seq[qp+1:qp+11]
            # mismatches vs ref within read
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            seqs.append(dict(start=r.reference_start, rlen=r.infer_read_length(),
                             pos_in_read=qp, L=r.infer_read_length(),
                             base=b, bq=q, qwin=nq, ctx=ctx, nm=nm,
                             fwd=(not r.is_reverse), flag=r.flag,
                             cigar=r.cigarstring))
    alt_reads = [s for s in seqs if s["base"] == "T"]
    ref_reads = [s for s in seqs if s["base"] == "C"]
    print(f"covering={len(seqs)} alt(T)={len(alt_reads)} ref(C)={len(ref_reads)}")
    print("-- ALT reads detail --")
    for s in alt_reads:
        print(f"start={s['start']} L={s['L']} posInRead={s['pos_in_read']} fwd={s['fwd']} bq={s['bq']} qwin={s['qwin']} NM={s['nm']} cigar={s['cigar']}")
        print(f"   ctx={s['ctx']}")
    if ref_reads:
        qs = [s["bq"] for s in ref_reads if s["bq"] is not None]
        print(f"REF bq median={statistics.median(qs)} min={min(qs)}")
        pir = [s["pos_in_read"]/s["L"] for s in ref_reads]
        print(f"REF pos-in-read frac: min={min(pir):.2f} max={max(pir):.2f}")

# reference context from a read sequence not needed; instead print local consensus of C reads
bam = bam_access.open_tumor()
pos_ctx = []
for r in bam.fetch(CHROM, POSL - 30, POS + 30):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.seq is None:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if POSL - 20 <= rp <= POSL + 20:
            b = r.seq[qp]
            q = r.query_qualities[qp] if r.query_qualities else -1
            if len(pos_ctx) <= (rp - (POSL - 20)):
                pos_ctx.append({b: 0})
            idx = rp - (POSL - 20)
            while len(pos_ctx) <= idx:
                pos_ctx.append({})
            pos_ctx[idx][b] = pos_ctx[idx].get(b, 0) + 1
print("== local base counts (tumor, -20..+20) ==")
from_pos = 0
for i, c in enumerate(pos_ctx):
    p = POSL - 20 + i + 1
    mark = " <-- POS" if p == POS else ""
    print(p, c, mark)