#!/usr/bin/env python
"""Pass 3: for every primary read covering 105598606 (0-based 105598605),
print ref-span, strand, seq/bq across ref 105598590..105598616, plus
per-read T-run length and whether read carries a T at 606.
Also: count T-calls at 606 (1-based) by strand and by query offset-in-read."""
import sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 105598605  # 0-based for variant 1-based 105598606
LO = 105598595
HI = 105598617     # 1-based 105598616 inclusive -> 0-based window 105598594..105598616

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = []
    for aln in bam.fetch("chr7", POS0 - 60, POS0 + 61):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        # map ref pos -> query offset
        ref_pos = aln.reference_start
        qi = 0
        m = {}
        ind = []
        for op, l in (aln.cigartuples or []):
            if op == 5:
                continue
            if op == 4:
                qi += l
            elif op in (2, 3):
                ref_pos += l
            elif op in (0, 7, 8):
                for k in range(l):
                    m[ref_pos + k] = qi + k
                ref_pos += l
                qi += l
            elif op == 1:
                ind.append((ref_pos, "I", l))
                qi += l
            else:
                ind.append((ref_pos, op, l))
                ref_pos += l
        if POS0 not in m:
            continue
        def sub(a, b):
            out = ""
            for p in range(a, b):
                if p in m:
                    q = m[p]
                    bq = aln.query_qualities[q] if aln.query_qualities is not None else None
                    out += seq[q] + ("" if bq is None else str(bq))
                else:
                    out += "*"
            return out
        # count reference T-homopolymer extent in the read: walk left from POS0-1 while ref base is T consensus
        # count T's in read from 1055985960..605
        run_t = sum(1 for p in range(105598596 - 1, POS0) if p in m and seq[m[p]].upper() == "T")
        bq_here = aln.query_qualities[m[POS0]] if aln.query_qualities is not None else None
        rows.append(dict(qname=aln.query_name[-8:], rev=aln.is_reverse, mapq=aln.mapping_quality,
                         start=int(aln.reference_start) + 1, qpos=m[POS0], qlen=aln.query_length,
                         base=seq[m[POS0]].upper(), bq=bq_here, runT=run_t,
                         span=f"{aln.reference_start+1}-{aln.reference_end}",
                         seqctx=sub(LO, HI), indels=ind))
    bam.close()
    fwd = [r for r in rows if not r["rev"]]
    rev = [r for r in rows if r["rev"]]
    print(f"===== {tag}: covering reads fwd={len(fwd)} rev={len(rev)}")
    print("FWD reads (base@606, bq, T-run 596-605 in read, qpos/qlen, seq+mq 105598595-105598616):")
    for r in sorted(fwd, key=lambda x: x["start"]):
        print(f"  {r['base']} bq={r['bq']:<3} runT={r['runT']} q={r['qpos']}/{r['qlen']} mq={r['mapq']} start={r['start']} {r['qname']} ind={r['indels']} :: {r['seqctx']}")
    print("REV reads:")
    for r in sorted(rev, key=lambda x: x["start"]):
        print(f"  {r['base']} bq={r['bq']:<3} runT={r['runT']} q={r['qpos']}/{r['qlen']} mq={r['mapq']} start={r['start']} {r['qname']} ind={r['indels']} :: {r['seqctx']}")