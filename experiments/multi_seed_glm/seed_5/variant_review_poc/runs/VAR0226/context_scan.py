#!/usr/bin/env python
"""Scratch analysis for VAR0226: context around chr4:134864065 G>C.

Questions:
 1. Is NM~4 on alt reads actually elevated vs ref reads at this locus?
 2. Do alt reads share correlated neighboring mismatches (misalignment/paralog signature)?
 3. Any neighboring variant signal (other alt alleles) in a +/- 100bp window?
 4. Does the reference carry MD tags so we can identify true ref base per column?
"""
import sys, os, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr4", 134864065  # 1-based
POS0 = POS - 1
REF, ALT = "G", "C"
WIN = 60

def md_ok(aln):
    try:
        aln.get_tag("MD")
        return True
    except KeyError:
        return False

def analyze(bam, tag):
    reads = list(bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))
    alts = []
    refs = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        nms = None
        try:
            nms = int(a.get_tag("NM"))
        except KeyError:
            pass
        has_md = md_ok(a)
        # find base at the locus
        qpos = None
        for cp in a.get_aligned_pairs(matches_only=True, with_seq=False):
            if cp[1] == POS0:
                qpos = cp[0]
                break
        if qpos is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qpos].upper()
        rec = dict(nm=nms, md=has_md, mapq=a.mapping_quality, rev=a.is_reverse,
                   start=int(a.reference_start), end=int(a.reference_end),
                   qlen=a.query_length, pos=qpos)
        if base == ALT:
            alts.append((rec, a, qpos))
        elif base == REF:
            refs.append((rec, a, qpos))
    nm_ref = [r["nm"] for r, _, _ in refs if r["nm"] is not None]
    nm_alt = [r["nm"] for r, _, _ in alts if r["nm"] is not None]
    print(f"[{tag}] fetched={len(reads)} ref@locus={len(refs)} alt@locus={len(alts)}")
    if nm_ref:
        print(f"  REF reads NM: n={len(nm_ref)} med={st.median(nm_ref)} mean={st.mean(nm_ref):.2f} min={min(nm_ref)} max={max(nm_ref)} dist={dict(sorted(Counter(nm_ref).items()))}")
    if nm_alt:
        print(f"  ALT reads NM: n={len(nm_alt)} med={st.median(nm_alt)} mean={st.mean(nm_alt):.2f} min={min(nm_alt)} max={max(nm_alt)} dist={dict(sorted(Counter(nm_alt).items()))}")
    md_any = any(r["md"] for r, _, _ in refs[:200]) or any(r["md"] for r, _, _ in alts)
    print(f"  MD tags present on any read: {md_any}")
    if md_any:
        mismatch_profile(bam, refs, alts, tag)

def mismatch_profile(bam, refs, alts, tag):
    """Per-column mismatch vs ref using MD from one ref read's reference sequence
    is awkward; instead compare each read's aligned query base to the reference
    base implied by the pileup consensus of high-MQ ref reads (majority)."""
    # collect per-read per-column query bases across window
    percol_reads = defaultdict(list)  # col -> list of (read_id, base, is_alt_read)
    for label, group in (("ref", refs), ("alt", alts)):
        for i, (rec, a, _) in enumerate(group):
            rid = f"{label}{i}"
            for cp in a.get_aligned_pairs(matches_only=True, with_seq=False):
                q, p = cp
                if abs(p - POS0) > WIN:
                    continue
                if a.query_sequence is None:
                    continue
                percol_reads[p].append((rid, a.query_sequence[q].upper(), label))
    # consensus per column from the most-covered ref reads; then count alt-read mismatches
    print("  per-column non-consensus bases (window, min coverage>=20 for consensus):")
    rows = []
    for p, lst in sorted(percol_reads.items()):
        refbases = [b for rid, b, lab in lst if lab == "ref"]
        if len(refbases) < 20:
            continue
        cb, cn = Counter(refbases).most_common(1)[0]
        # mismatch rate among ref-supporting and alt-supporting reads at this column
        m_ref = sum(1 for rid, b, lab in lst if lab == "ref" and b != cb)
        n_ref = sum(1 for rid, b, lab in lst if lab == "ref")
        m_alt = sum(1 for rid, b, lab in lst if lab == "alt" and b != cb)
        n_alt = sum(1 for rid, b, lab in lst if lab == "alt")
        if p == POS0:
            print(f"    POS {p+1}: consensus={cb} n_ref={n_ref} m_ref={m_ref} n_alt={n_alt} m_alt={m_alt}")
        if m_ref / max(1, n_ref) > 0.02 or m_alt > 0:
            rows.append((p + 1, cb, n_ref, m_ref, n_alt, m_alt))
    for r in rows[:40]:
        print(f"    col {r[0]} cons={r[1]} n_ref={r[2]} mm_ref={r[3]} n_alt={r[4]} mm_alt={r[5]}")
    # how many distinct columns do alt reads mismatch at?
    if alts:
        alt_mm_cols = defaultdict(int)
        for lst in percol_reads.values():
            for rid, b, lab in lst:
                pass
        # per alt read mismatch columns
        per_alt = defaultdict(list)
        for p, lst in percol_reads.items():
            refbases = [b for rid, b, lab in lst if lab == "ref"]
            if len(refbases) < 20:
                continue
            cb = Counter(refbases).most_common(1)[0][0]
            for rid, b, lab in lst:
                if lab == "alt" and b != cb:
                    per_alt[rid].append(p + 1)
        for rid in sorted(per_alt):
            print(f"    read {rid} mismatch columns vs consensus: {per_alt[rid]}")

for path, tag in ((("/t", "TUMOR"))[:2], ):
    pass

bam = bam_access.open_tumor()
analyze(bam, "TUMOR")
bam.close()
bam = bam_access.open_normal()
analyze(bam, "NORMAL")
bam.close()