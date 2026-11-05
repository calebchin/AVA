#!/usr/bin/env python
"""Custom read-level inspection for VAR0255 chr7:151467026 G>A (scratch tool, not evidence)."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 151467026 - 1, "G", "A"

def inspect(name, bam):
    print("=" * 20, name, "=" * 20)
    alt_reads, ref_reads_fwd, ref_reads_rev = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if qpos is not None and a.query_sequence else None
            bq = int(a.query_qualities[qpos]) if qpos is not None and a.query_qualities is not None else None
            rec = dict(qname=a.query_name, base=base, bq=bq, mapq=a.mapping_quality,
                       is_rev=a.is_reverse, qpos=qpos, qlen=a.query_length,
                       start=a.reference_start, cig=a.cigarstring[:60] if a.cigarstring else None,
                       mate_pos=a.next_reference_start, mate_rev=a.mate_is_reverse,
                       paired=a.is_proper_pair)
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            if base == ALT:
                alt_reads.append(rec)
            elif base == REF:
                (ref_reads_fwd if not a.is_reverse else ref_reads_rev).append(rec)
    print(f"alt={len(alt_reads)} ref_fwd={len(ref_reads_fwd)} ref_rev={len(ref_reads_rev)}")
    for r in alt_reads:
        # distance from each end, in fragment-strand terms
        print(json.dumps(r))
    # For alt reads: fetch mates and check mate base at locus
    print("--- mate check ---")
    for r in alt_reads:
        try:
            pass
        except Exception:
            pass

def mate_check(name, bam):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        alts = {pr.alignment.query_name: pr for pr in col.pileups
                if pr.alignment.query_sequence and pr.query_position is not None
                and pr.alignment.query_sequence[pr.query_position].upper() == ALT}
        break
    names = set(alts)
    print(f"[{name}] alt read names: {sorted(names)}")
    for a in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if a.query_name in names:
            pass
    # examine full alt reads: sequence context around variant, mismatch positions
    seen = set()
    for a in bam.fetch(CHROM, POS0 - 1, POS0):
        if a.query_name not in names or a.query_name in seen or a.is_secondary or a.is_supplementary:
            continue
        seen.add(a.query_name)
        seq = a.query_sequence
        qual = a.query_qualities
        # find variant offset with CIGAR
        refpos = a.reference_start
        var_qpos = None
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                if refpos <= POS0 < refpos + l:
                    var_qpos = (POS0 - refpos) + a.query_alignment_start if False else None
                refpos += l
            elif op == 1:
                pass
        # simpler: use pileup offset from earlier map; recompute via get_aligned_pairs
        var_qpos2 = None
        for qp, rp in a.get_aligned_pairs():
            if rp == POS0:
                var_qpos2 = qp
                break
        print(f"[{name}] {a.query_name} rev={a.is_reverse} qlen={a.query_length} start={a.reference_start} "
              f"var_qpos={var_qpos2} dist_right={a.query_length-1-var_qpos2 if var_qpos2 is not None else None}")
        s = max(0, var_qpos2 - 8); e = min(len(seq), var_qpos2 + 9)
        print("      ctx:", seq[s:e], " qual:",
              list(qual[s:e]) if qual is not None else None)
        # count mismatches vs ref around variant: show all differing positions genome-wide in read
        mism = []
        refpos = a.reference_start
        qi = 0
        for op, l in (a.cigartuples or []):
            if op == 0:
                for k in range(l):
                    if seq[qi + k].upper() != REFBASE(refpos + k):
                        mism.append(refpos + k)
                refpos += l; qi += l
            elif op == 1:
                qi += l
            elif op == 2:
                refpos += l
            elif op == 4:
                qi += l
        print("      mismatch_positions:", mism[:40], "NM-tag:", a.get_tag("NM") if a.has_tag("NM") else None)
        # base at position 0 of read and last 3 bases
        print("      read5:", seq[:6], "read3:", seq[-6:], "qual5:", list(qual[:6]) if qual is not None else None,
              "qual3:", list(qual[-6:]) if qual is not None else None)

_refseq = {}
def REFBASE(p):
    # no reference genome available; use pileup consensus per-position cache instead
    return _refseq.get(p, "?")

def build_consensus(bam, name):
    # get reference base at each position from majority vote of reads
    import collections
    for a in bam.fetch(CHROM, POS0 - 60, POS0 + 60):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or not a.query_sequence:
            continue
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if POS0 - 60 <= rp <= POS0 + 60 and _refseq.get(rp) is None:
                _refseq.setdefault(rp, collections.Counter())[a.query_sequence[qp].upper()]
    for p in list(_refseq):
        c = _refseq[p] if isinstance(_refseq[p], collections.Counter) else None
        if c is not None and c:
            _refseq[p] = c.most_common(1)[0][0]
        elif c is not None:
            del _refseq[p]

t = bam_access.open_tumor()
n = bam_access.open_normal()
build_consensus(t, "tumor")
print("consensus base at variant pos:", _refseq.get(POS0))
inspect("TUMOR", t)
mate_check("TUMOR", t)
mate_check("NORMAL", n)
t.close(); n.close()