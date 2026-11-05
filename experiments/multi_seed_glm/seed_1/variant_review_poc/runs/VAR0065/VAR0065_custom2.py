#!/usr/bin/env python
"""Custom v2: reconstruct local reference from NM=0 ref reads at chr1:12700623,
then compute true per-nucleotide mismatch profiles for the 4 alt reads and a
ref-read control, plus local sequence context and alt-read haplotype sharing."""
import os, sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 12700623, "G", "T"
POS0 = POS1 - 1
FLANK = 15

def refmap(aln):
    ref2q = {}
    rp, qp = aln.reference_start, 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for k in range(l):
                ref2q[rp + k] = qp + k
            rp += l; qp += l
        elif op == 1:
            qp += l
        elif op in (2, 3):
            rp += l
        elif op == 4:
            qp += l
    return ref2q

def window_seq_pair(aln, rp_center):
    ref2q = refmap(aln)
    seq = aln.query_sequence
    qual = aln.query_qualities
    out = {}
    for d in range(-FLANK, FLANK + 1):
        p = rp_center + d
        if p in ref2q:
            q = ref2q[p]
            out[d] = (seq[q].upper(), int(qual[q]) if qual else None)
    return out

def main():
    bt = bam_access.open_tumor()
    ref_reads, alt_reads = [], []
    for aln in bt.fetch(CHROM, POS0 - FLANK - 5, POS0 + FLANK + 5):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        ref2q = refmap(aln)
        if POS0 not in ref2q:
            continue
        base = aln.query_sequence[ref2q[POS0]].upper()
        nm = aln.get_tag("NM") if aln.has_tag("NM") else -1
        rec = dict(aln=aln, base=base, nm=nm, ref_start=int(aln.reference_start),
                   rev=aln.is_reverse, mapq=aln.mapping_quality,
                   qpos=ref2q[POS0], qlen=aln.query_length,
                   read1=aln.is_read1)
        (ref_reads if base == REF else (alt_reads if base == ALT else rec and ref_reads)).append(rec) \
            if base in (REF, ALT) else None
    # reference baseline: consensus over NM==0 ref reads
    consensus = {}
    for r in ref_reads:
        if r["nm"] != 0:
            continue
        w = window_seq_pair(r["aln"], POS0)
        for d, (b, q) in w.items():
            consensus.setdefault(d, Counter())[b] += 1
    refbase = {d: c.most_common(1)[0][0] for d, c in consensus.items()}
    cov = {d: sum(c.values()) for d, c in consensus.items()}
    print("LOCAL REF CONTEXT (dp: base  cov):")
    print("  " + " ".join(f"{d:+d}:{refbase.get(d,'-')}" for d in sorted(refbase)))
    print("  cov min in window:", min(cov.get(d, 0) for d in range(-FLANK, FLANK + 1)))

    print("\nALT-READ TRUE MISMATCH PROFILES (vs NM=0 reference baseline):")
    for r in alt_reads:
        w = window_seq_pair(r["aln"], POS0)
        mism = [(d, w[d][0], w[d][1]) for d in sorted(w)
                if d != 0 and refbase.get(d) and w[d][0] != refbase[d] and (w[d][1] or 0) > 15]
        lowq = [(d, w[d][0], w[d][1]) for d in sorted(w)
                if d != 0 and w[d][1] is not None and w[d][1] <= 15]
        print(f"  strand={'-' if r['rev'] else '+'} mapq={r['mapq']} read1={r['read1']} "
              f"ref_start={r['ref_start']} nm={r['nm']} cycle={r['qpos']+1}/{r['qlen']} "
              f"varBQ={r['aln'].query_qualities[r['qpos']] if r['aln'].query_qualities else None}")
        print(f"     real mismatches>BQ15 in +/-{FLANK}: {mism}")
        print(f"     flanking bases<=BQ15 (non-variant): {lowq}")
        print(f"     haplotype window: {''.join(w[d][0] for d in sorted(w) if refbase.get(d))}")
    print("\nREF-READ CONTROL (2 NM=0 reads, mismatch count same way):")
    ctrl = [r for r in ref_reads if r["nm"] == 0][:2]
    for r in ctrl:
        w = window_seq_pair(r["aln"], POS0)
        mism = [(d, w[d][0], w[d][1]) for d in sorted(w)
                if d != 0 and refbase.get(d) and w[d][0] != refbase[d] and (w[d][1] or 0) > 15]
        print(f"     mapq={r['mapq']} ref_start={r['ref_start']} strand={'-' if r['rev'] else '+'} mism={mism}")
    # alt-read strand vs read1/read2 pattern of ref reads
    print("\nREAD-PAIR MEMBER / STRAND STRUCTURE:")
    print("  ref: fwd=%d rev=%d | read1fwd(read2rev) vs read2fwd(read1rev)?" % (
        sum(1 for r in ref_reads if not r["rev"]), sum(1 for r in ref_reads if r["rev"])))
    for r in alt_reads:
        print(f"     alt read1={r['read1']} rev={r['rev']} ref_start={r['ref_start']} mapq={r['mapq']}")
    bt.close()

if __name__ == "__main__":
    main()