#!/usr/bin/env python
"""VAR0154 probe v4: alt-read CIGARs, mismatch letters, local error landscape."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 53260314, "C", "T"
POS0 = POS1 - 1

def dump(bam, tag):
    reads = [r for r in bam.fetch(CHROM, POS0 - 120, POS0 + 120)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    print(f"===== {tag} =====")
    # per-base observed-base counts across +/-60 window (error landscape)
    bypos = collections.defaultdict(collections.Counter)
    for r in reads:
        for qpos, rpos, s in r.get_aligned_pairs(with_seq=True):
            if qpos is None or rpos is None or not isinstance(s, str):
                continue
            if rpos > POS0 + 60 or rpos < POS0 - 60:
                continue
            bypos[rpos][r.query_sequence[qpos].upper()] += 1
    print("-- window error profile: offset (rel to candidate) -> observed-base counts (majority = ref) --")
    for rpos in sorted(bypos):
        if rpos == POS0:
            continue
        c = bypos[rpos]
        refb, rc = c.most_common(1)[0]
        non = {b: v for b, v in c.items() if b != refb}
        nc = sum(non.values())
        if nc:
            print(f"  {rpos - POS0:+4d}: ref={refb}  {dict(c)}  (n={sum(c.values())})")

    # alt reads detail
    print("-- alt reads --")
    for r in reads:
        pairs = list(r.get_aligned_pairs(with_seq=True))
        cq = None
        for qpos, rpos, s in pairs:
            if rpos == POS0 and qpos is not None:
                cq = qpos
                break
        if cq is None or r.query_sequence[cq].upper() != ALT:
            continue
        indel_positions = []
        qpos = 0
        for op, l in (r.cigartuples or []):
            if op in (1, 2):
                indel_positions.append((op, l, qpos))
            if op in (0, 1, 4):
                qpos += l
        mm = []
        for qpos, rpos, s in pairs:
            if qpos is None or rpos is None or not isinstance(s, str):
                continue
            sref = s.upper() if not r.is_reverse else s.upper().translate(str.maketrans("ACGT", "TGCA"))
            qb = r.query_sequence[qpos].upper()
            if rpos != POS0 and qb != sref:
                mm.append((qpos - cq, qb, sref, int(r.query_qualities[qpos])))
        raw = r.query_sequence[max(cq - 7, 0):cq + 8].upper()
        print(dict(qname=r.query_name, rev=r.is_reverse, cigar=r.cigarstring,
                   cand_qpos=cq, qlen=r.query_length, bq=int(r.query_qualities[cq]),
                   nm=(int(r.get_tag("NM")) if r.has_tag("NM") else -1),
                   indels=sorted([(o, l, q - cq) for o, l, q in indel_positions], key=lambda x: abs(x[2]))[:2],
                   mm_around_cand=sorted(mm, key=lambda x: abs(x[0]))[:8],
                   raw15=raw, mate_start=r.next_reference_start - 1))

for name, opener in dict(TUMOR=bam_access.open_tumor, NORMAL=bam_access.open_normal).items():
    bam = opener()
    dump(bam, name)
    bam.close()