#!/usr/bin/env python
"""VAR0095 custom read context (clean pass): per-read mismatch map vs local consensus."""
import sys
import json
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr14", 28467333
POS0 = POS - 1
W0, W1 = POS0 - 150, POS0 + 150
REF, ALT = "A", "G"


def build_consensus(bam):
    cons = {}
    for col in bam.pileup(CHROM, W0, W1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        rp = col.reference_pos
        if not (W0 <= rp < W1):
            continue
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            c[b] = c.get(b, 0) + 1
        if c:
            cons[rp] = (max(c, key=c.get), c)
    return cons


def read_mismatches(aln, cons):
    """Mismatch list vs consensus using CIGAR walk. Returns (mism list, nm tag)."""
    seq = aln.query_sequence
    qual = aln.query_qualities
    mism = []
    if seq is None or aln.cigartuples is None:
        return mism, None
    q = 0
    r = aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            for i in range(ln):
                if r in cons:
                    rb = cons[r][0]
                    qb = seq[q + i].upper()
                    if qb != rb:
                        bqv = int(qual[q + i]) if qual is not None else None
                        mism.append(dict(qpos=q + i, refpos=r, read=qb, ref=rb, bq=bqv))
                r += 1
            q += ln
        elif op == 1:
            q += ln
        elif op in (2, 3):
            r += ln
        elif op == 4:
            q += ln
        elif op == 5:
            pass
        else:
            q += ln  # rough
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    return mism, nm


def view(bam, tag):
    cons = build_consensus(bam)
    locus_counts = cons.get(POS0, (None, {}))[1]
    print(f"==== {tag} ==== reads spanning locus:")
    reads = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None or aln.cigartuples is None:
            continue
        # locate query pos of locus
        q = 0
        r = aln.reference_start
        locus_q = None
        for op, ln in aln.cigartuples:
            if op in (0, 7, 8):
                if r <= POS0 < r + ln:
                    locus_q = q + (POS0 - r)
                    break
                r += ln
                q += ln
            elif op == 1:
                q += ln
            elif op in (2, 3):
                r += ln
            elif op == 4:
                q += ln
        if locus_q is None:
            continue
        base = aln.query_sequence[locus_q].upper()
        bq = int(aln.query_qualities[locus_q]) if aln.query_qualities is not None else None
        mism, nm = read_mismatches(aln, cons)
        qlen = aln.query_length or len(aln.query_sequence)
        reads.append(dict(
            base=base, bq=bq, qpos=locus_q, read_len=qlen,
            d_left=locus_q, d_right=qlen - 1 - locus_q,
            mapq=int(aln.mapping_quality), rev=aln.is_reverse,
            start=int(aln.reference_start), nm=nm,
            n_mism=len(mism),
            mism=[(m["qpos"], m["refpos"] + 1, m["read"], m["ref"], m["bq"]) for m in mism],
        ))
    reads.sort(key=lambda d: (d["base"] != ALT, -d["n_mism"]))
    for r in reads:
        mark = "  <<< ALT" if r["base"] == ALT else ""
        print(json.dumps(r) + mark)
    nms = [r["nm"] for r in reads if r["nm"] is not None]
    print(f"reads_at_locus={len(reads)} nm: mean={round(st.mean(nms),2) if nms else None} "
          f"max={max(nms) if nms else None} "
          f"frac_ge8={round(sum(1 for n in nms if n>=8)/len(nms),3) if nms else None} "
          f"frac_ge5={round(sum(1 for n in nms if n>=5)/len(nms),3) if nms else None}")
    # context: consensus around locus
    ctx = "".join((cons.get(p, ("?",))[0] or "?") for p in range(POS0 - 15, POS0 + 15))
    print("local consensus +/-15:", ctx)


for tag, op in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = op()
    view(bam, tag)
    bam.close()