#!/usr/bin/env python
"""Full-read mismatch maps for the 2 alt reads + profile of other odd reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from collections import Counter

W = 400  # consensus window for reference-proxy
LO, HI = 21192501 - W, 21192501 + W
SITE0 = 21192500
ALT_Q = {"K00139:315:HKKFGBBXX:3:1105:7364:21569", "K00139:315:HKKFGBBXX:1:2220:29105:5536"}


def consensus(bam):
    cons = {}
    for col in bam.pileup("chr13", LO, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is not None and aln.query_sequence is not None:
                c[aln.query_sequence[pr.query_position].upper()] += 1
        if c:
            cons[p] = c.most_common(1)[0][0]
    return cons


def run(tag, opener):
    bam = opener()
    cons = consensus(bam)
    print(f"===== {tag.upper()} =====")
    for aln in bam.fetch("chr13", LO, HI):
        if aln.query_name not in ALT_Q:
            continue
        nm = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            pass
        print(f"ALTREAD {aln.query_name} rev={aln.is_reverse} MQ={aln.mapping_quality} NM={nm} "
              f"cigar={aln.cigarstring}")
        refp = aln.reference_start
        qpos = 0
        mism = []
        for op, l in aln.cigartuples or []:
            if op == 0 or op == 7 or op == 8:
                for i in range(l):
                    rb = aln.query_sequence[qpos + i].upper()
                    cb = cons.get(refp + i, "?")
                    bq = aln.query_qualities[qpos + i] if aln.query_qualities is not None else None
                    if rb != cb:
                        mism.append((refp + i + 1, cb, rb, bq))
                refp += l; qpos += l
            elif op == 1:
                ins = aln.query_sequence[qpos:qpos + l]
                insq = ([aln.query_qualities[qpos + i] for i in range(l)]
                        if aln.query_qualities is not None else [])
                cprev = cons.get(refp - 1, "?"); cnext = cons.get(refp, "?")
                print(f"  INSERTION @{refp+1}(after {cprev}) len={l} bases={ins} BQ={insq} "
                      f"nextRefBase={cnext}")
                qpos += l
            elif op == 2:
                print(f"  DELETION @{refp+1} len={l} deletedRef={''.join(cons.get(refp+i,'?') for i in range(l))}")
                refp += l
            elif op == 4:
                sc = aln.query_sequence[qpos:qpos + l]
                qpos += l
                print(f"  SOFTCLIP len={l} atReadPos{qpos-l} bases={sc}")
            else:
                refp += l if op not in (5, 6) else 0
        print(f"  mismatches vs consensus: {mism}")
    bam.close()


run("tumor", bam_access.open_tumor)

# odd reads at the site
bam = bam_access.open_tumor()
print("== tumor odd reads (non CA pattern at 21192500/01) ==")
for col in bam.pileup("chr13", SITE0, SITE0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None:
            continue
        seq = aln.query_sequence
        b01 = seq[qp].upper()
        # base at 21192500 via cigar walk
        refp = aln.reference_start; qpos2 = 0; b00 = "-"
        for op, l in aln.cigartuples or []:
            if op in (0, 7, 8):
                if refp <= SITE0 - 1 < refp + l:
                    b00 = seq[qpos2 + (SITE0 - 1 - refp)].upper()
                refp += l; qpos2 += l
            elif op == 1:
                qpos2 += l
            elif op == 2:
                refp += l
            elif op == 4:
                qpos2 += l
        if (b00, b01) not in (("C", "A"), ("G", "G")):
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            q = aln.query_qualities
            bq00 = aln.query_qualities[qp] if False else None
            print(f"  {aln.query_name} rev={aln.is_reverse} MQ={aln.mapping_quality} NM={nm} "
                  f"pattern=({b00},{b01}) bq@site={q[qp] if q is not None else None} cig={aln.cigarstring}")
bam.close()