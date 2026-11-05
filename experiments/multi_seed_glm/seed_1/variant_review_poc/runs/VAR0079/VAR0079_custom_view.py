#!/usr/bin/env python3
"""VAR0079 custom read-level view (run from private dir; uses shared bam_access helper).
Adds: per-read mismatch maps for alt reads vs ref reads, local context
(homopolymer/low-complexity check), nearby indels, strand-specific alt pattern.
"""
import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr8", 52328800, "G", "T"
POS0 = POS1 - 1

CONSENSUS = {}

def build_consensus(bam, lo, hi, n_reads=60):
    """Majority base among primary reads at each position (approx ref)."""
    reads = [r for r in bam.fetch(CHROM, lo, hi)
             if not r.is_secondary and not r.is_supplementary and not r.is_duplicate][:n_reads]
    for p in range(lo, hi):
        bases = {}
        for r in reads:
            if r.cigartuples is None:
                continue
            roff = r.reference_start
            qoff = 0
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):
                    if roff <= p < roff + ln:
                        b = r.query_sequence[qoff + (p - roff)]
                        bases[b.upper()] = bases.get(b.upper(), 0) + 1
                    qoff += ln
                    roff += ln
                elif op == 1:
                    qoff += ln
                elif op == 2:
                    roff += ln
                elif op == 4 or op == 5:
                    qoff += ln if op == 4 else 0
        if bases:
            best = max(bases.items(), key=lambda kv: kv[1])
            if best[1] >= 3:
                CONSENSUS[p + 1] = best[0]  # 1-based

def read_mismatch_positions(aln):
    """Return dict {1-based_ref_pos: base_in_read} for positions differing from local consensus.
    Uses cigar walk: query_sequence excludes hard-clipped bases."""
    seq = aln.query_sequence
    if seq is None:
        return {}
    out = {}
    roff = aln.reference_start
    qoff = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                p1 = roff + i + 1
                cb = CONSENSUS.get(p1)
                qb = seq[qoff + i]
                if cb and qb and cb.upper() != qb.upper():
                    out[p1] = qb
            qoff += ln
            roff += ln
        elif op == 1:
            qoff += ln
        elif op == 2:
            roff += ln
        elif op == 3:
            roff += ln
        elif op == 4:
            qoff += ln
        # 5 (hard clip), 6 (pad): nothing
    return out

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
        print(f"===== {name} =====")
        CONSENSUS.clear()
        build_consensus(bam, POS0 - 60, POS0 + 60)
        reads = [r for r in bam.fetch(CHROM, POS0, POS0 + 1)]
        prim = [r for r in reads if not r.is_secondary and not r.is_supplementary]
        alts, refs = [], []
        for r in prim:
            if r.is_duplicate:
                continue
            qpos = r.query_position if False else None
            # base at locus
            seq = r.query_sequence
            off = POS0 - r.reference_start
            if r.cigartuples is None:
                continue
            # find query offset at POS0
            roff = 0
            qoff = None
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):  # M/=/X
                    if roff <= off < roff + ln:
                        qoff = off - roff + (0 if op != 8 else 0)
                        break
                    roff += ln
                elif op in (1,):  # I
                    roff += 0
                elif op == 4:
                    roff += 0
                elif op == 2:  # D
                    roff += ln
                else:
                    pass
            base = seq[qoff] if qoff is not None and qoff < len(seq) else None
            rec = dict(start=r.reference_start, strand="-" if r.is_reverse else "+",
                       mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                       cigar=r.cigarstring, base=base)
            (alts if base == ALT else refs).append((r, rec))
        print(f"total_primary_nondup={len(prim)} alts={len(alts)} refs={len(refs)}")
        for r, rec in alts:
            mm = read_mismatch_positions(r)
            # distance to read ends
            rd_len_q = r.query_length
            d_left = POS0 - r.reference_start + 1
            d_right = r.reference_end - POS0
            print(f"  ALT read start={rec['start']} strand={rec['strand']} mapq={rec['mapq']} NM={rec['nm']} "
                  f"cigar={rec['cigar']} qpos_off={off} d_left={d_left} d_right={d_right} "
                  f"mismatches={mm} fullseq_endclip={r.cigarstring[:40]}")
        # ref-read mismatch burden summary (first 25 refs) for comparison
        import statistics
        nms = [rec["nm"] for r, rec in refs[:60] if rec["nm"] is not None]
        if nms:
            print(f"  REF NM median={statistics.median(nms)} mean={sum(nms)/len(nms):.2f} max={max(nms)}")
        # nearby indels within 100bp (any read)
        indels = {}
        for r in prim:
            if r.cigartuples is None:
                continue
            roff = r.reference_start
            for op, ln in r.cigartuples:
                if op == 2 and abs(roff - POS0) < 100:
                    indels[f"del@{roff+1}"] = indels.get(f"del@{roff+1}", 0) + 1
                if op == 1:
                    indels.setdefault("ins", 0)
                    indels["ins"] += 0  # position needs query offset; count only
                    pass
                if op not in (4, 5, 6):
                    roff += ln if op in (0, 2, 3, 7, 8) else 0
        print(f"  nearby deletions(+-100bp): {indels}")
        # local base composition around locus (from ref reads' consensus) - check context via mismatches across pileup
        cnt = {}
        for r in prim[:40]:
            mm = read_mismatch_positions(r)
            for p, b in mm.items():
                if abs(p - POS1) <= 30:
                    cnt.setdefault(p, {})
                    cnt[p][b] = cnt[p].get(b, 0) + 1
        print(f"  mismatch clusters within 30bp of locus (pos: base->count, sampled 40 reads): {dict(sorted(cnt.items()))}")

if __name__ == "__main__":
    main()