#!/usr/bin/env python
"""Custom additional views for VAR0328 chr8:137228505 C>T (blind).
Adds: per-read mismatch positions/contexts, ref-NM baseline, end-dist of ALL reads,
local sequence context, fragment-id grouping of alt reads."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS - 1

def mism_positions(aln, chrom, bam):
    """List of (ref_pos0, read_base, ref_base) mismatches aligned in this read."""
    out = []
    refseq = bam.get_reference_sequence(chrom).upper() if hasattr(bam, "get_reference_sequence") else None
    for qp, rp in aln.get_aligned_pairs():
        if qp is None or rp is None:
            continue
        if aln.query_sequence is None:
            continue
        rb = refseq[rp].upper() if refseq and rp < len(refseq) else "N"
        qb = aln.query_sequence[qp].upper()
        if qb != rb:
            out.append((rp, qb, rb, int(aln.query_qualities[qp]) if aln.query_qualities else None))
    return out

def report(sample_name, opener):
    bam = opener()
    print(f"=== {sample_name} ===")
    # local reference context +/-15
    for it in bam.fetch(CHROM, POS0 - 15, POS0 + 15):
        refs = it
        break
    try:
        ctx = bam.fetch(CHROM, POS0 - 10, POS0 + 11)
        refseq = bam.get_reference_sequence(CHROM)
        lo, hi = POS0 - 10, POS0 + 11
        seq = refseq[lo:hi].upper()
        print(f"context[{lo+1}-{hi}] (pos of interest at offset 10): {seq}")
    except Exception as e:
        print("context fetch failed:", e)
    alts, refs_r, alldist, refnm = [], [], [], []
    fragstarts = collections.Counter()
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        # find qpos of our locus within this read
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = seq[qpos].upper()
        qlen = aln.query_length or len(seq)
        d = min(qpos, qlen - 1 - qpos)
        alldist.append(d)
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        mp = [m for m in mism_positions(aln, CHROM, bam) if m[0] != POS0]
        refnm.append(len(mp))
        if base == ALT:
            alts.append(dict(name=aln.query_name, strand="-" if aln.is_reverse else "+",
                             bq=bq, mapq=int(aln.mapping_quality), end_dist=d, qpos=qpos,
                             qlen=qlen, start=aln.reference_start,
                             other_mism=mp))
            fragstarts[(aln.reference_start, aln.next_reference_start,
                        "R" if aln.is_reverse else "F")] += 1
        elif base == REF:
            refs_r.append(d)
    n = len(refs_r)
    print(f"primary reads spanning: {n + len(alts)}, alt={len(alts)}, ref={n}")
    if n:
        refnm_sorted = sorted(refnm)
        print(f"ref-read other-mismatch counts: median={refnm_sorted[n//2]}, "
              f"mean={sum(refnm)/n:.2f}, max={refnm_sorted[-1]}, <=1: {sum(1 for x in refnm if x<=1)}/{n}")
        print(f"ref-read end_dist: median={sorted(refs_r)[n//2]}, within30={sum(1 for d in refs_r if d<=30)}/{n}")
    for a in alts:
        om = [(p + 1, qb, rb, bq) for (p, qb, rb, bq) in a["other_mism"]]
        print(f"ALT read {a['name']}: strand={a['strand']} bq={a['bq']} mq={a['mapq']} "
              f"end_dist={a['end_dist']} qpos={a['qpos']}/{a['qlen']} start={a['start']+1} "
              f"other_mism(n={len(om)})={om[:8]}")
    print(f"alt fragment groups (start,mate_start,orient): {dict(fragstarts)}")
    # alt read bases at neighboring positions +/-3 to spot correlated artifact
    bam.close()

report("tumor", bam_access.open_tumor)
report("normal", bam_access.open_normal)