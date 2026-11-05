# Compare alt-read mismatches against a read-derived reference consensus (tumor + normal).
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr3", 75808337, "G", "A"
POS0 = POS - 1
LO, HI = POS0 - 60, POS0 + 60

def load(bam):
    refs_by_pos = {}   # pos -> list of (base, bq, read_id)
    alts = []
    for a in bam.fetch(CHROM, max(0, LO), HI + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        qseq = a.query_sequence.upper()
        qual = a.query_qualities
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None or rp < LO or rp > HI:
                continue
            b = qseq[qp]
            bq = qual[qp] if qual is not None else None
            if rp == POS0 and b == ALT:
                alts.append(a)
            else:
                if bq is None or bq >= 30:
                    refs_by_pos.setdefault(rp, []).append((b, a.reference_id))
    return refs_by_pos, alts

def consensus(refs_by_pos):
    cons = {}
    for rp, obs in refs_by_pos.items():
        c = {}
        for b, _ in obs:
            c[b] = c.get(b, 0) + 1
        if c:
            cons[rp] = max(c, key=c.get)
    return cons

def mismatches(a, cons):
    qseq = a.query_sequence.upper()
    qual = a.query_qualities
    out = []
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or rp not in cons:
            continue
        b = qseq[qp]
        if b != cons[rp]:
            out.append((rp - POS, b, cons[rp], qual[qp] if qual is not None else None))
    return out

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    refs_by_pos, alts = load(bam)
    cons = consensus(refs_by_pos)
    print(f"== {name} == consensus at locus: {cons.get(POS0)}")
    for a in alts:
        mm = mismatches(a, cons)
        at_locus = [m for m in mm if m[0] == 0]
        others = [m for m in mm if m[0] != 0]
        print(f"alt read start={a.reference_start+1} rev={a.is_reverse} MQ={a.mapping_quality} "
              f"locus: {at_locus}")
        print(f"   other mismatches n={len(others)} offsets={[(m[0], m[1], m[2]) for m in others]}")
    # consensus bases at frequently-hit offsets for cross-check
    bam.close()