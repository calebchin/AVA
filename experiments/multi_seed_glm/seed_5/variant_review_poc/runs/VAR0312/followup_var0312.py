#!/usr/bin/env python
"""Focused follow-up: MD/mismatch profiles of the 3 alt reads, co-mismatch
cluster check in +-150bp, and what the few NM>=1 ref reads look like."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 81846098
POS0 = POS1 - 1
LO, HI = POS0 - 150, POS0 + 151


def md_positions(aln):
    """0-based read offsets of mismatches + ref base at each, from MD tag."""
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    out = []
    if not md:
        return out, None
    i, off = 0, 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c in "ACGTN":
            off += int(num or 0); num = ""
            out.append((off, c)); off += 1; i += 1; continue
        # deletion
        if c == "^":
            j = i + 1
            while j < len(md) and md[j] in "ACGTN":
                j += 1
            out.append((off, "^" + md[i + 1:j])); off += 1; i = j; num = ""; continue
        i += 1
    return out, md


bt = bam_access.open_tumor()
bn = bam_access.open_normal()

print("== alt reads: full MD/CIGAR/mismatch profile ==")
for a in bt.fetch(CHROM, LO, HI):
    if not (a.reference_start <= POS0 < a.reference_end):
        continue
    if a.is_secondary or a.is_supplementary:
        continue
    cigar = "".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in (a.cigartuples or []))
    # base at the candidate position
    mm, md = md_positions(a)
    # find query base at candidate offset
    pairs = {p: q for p, q in a.get_aligned_pairs()}
    # get_aligned_pairs returns [(qpos-or-None, rpos)]; build rpos->qpos map
    r2q = {}
    for q, r in a.get_aligned_pairs():
        if r is not None and q is not None:
            r2q[r] = q
    qbase = cand_bq = None
    if POS0 in r2q:
        qi = r2q[POS0]
        qbase = a.query_sequence[qi]
        cand_bq = int(a.query_qualities[qi]) if a.query_qualities else None
    # translate mismatch read-offsets to ref coords
    mm_ref = [(a.reference_start + off + 1, refbase) for off, refbase in mm]
    tag = "ALT" if (qbase and qbase.upper() == "T") else "ref"
    print(f" {tag} {a.query_name[:38]} rev={a.is_reverse} start={a.reference_start+1} cigar={cigar} "
          f"NM={a.get_tag('NM') if a.has_tag('NM') else None} MD={md} base@POS={qbase} bq@POS={cand_bq} mapq={a.mapping_quality}")
    print(f"      mismatches(ref1based,refbase)={mm_ref}  rel_to_candidate={[x - POS1 for x, _ in mm_ref]}")

print()
print("== ref reads in window with NM>=1 (misalignment baseline nearby) ==")
n_ref_nm = 0
co = Counter()
for a in bt.fetch(CHROM, LO, HI):
    if not (a.reference_start <= POS0 < a.reference_end):
        continue
    if a.is_secondary or a.is_supplementary:
        continue
    nm = a.get_tag("NM") if a.has_tag("NM") else 0
    cigar = "".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in (a.cigartuples or []))
    r2q = {r: q for q, r in a.get_aligned_pairs() if q is not None and r is not None}
    qbase = a.query_sequence[r2q[POS0]].upper() if POS0 in r2q and a.query_sequence else None
    if qbase == "T":
        continue
    if nm >= 1:
        n_ref_nm += 1
        mm, md = md_positions(a)
        mm_ref = [(a.reference_start + off + 1, refbase) for off, refbase in mm]
        print(f" ref NM={nm} start={a.reference_start+1} cigar={cigar} MD={md} rel={[x - POS1 for x, _ in mm_ref]}")
print(f"ref reads with NM>=1 in window: {n_ref_nm}")

print()
print("== neighbourhood pileup: any site within +-150 where the 3 alt reads deviate together ==")
alt_names = set()
for a in bt.fetch(CHROM, POS0, POS0 + 1):
    if a.reference_start <= POS0 < a.reference_end and not (a.is_secondary or a.is_supplementary):
        r2q = {r: q for q, r in a.get_aligned_pairs() if q is not None and r is not None}
        if POS0 in r2q and a.query_sequence[r2q[POS0]].upper() == "T":
            alt_names.add(a.query_name)
print("alt read names:", alt_names)
for p in range(LO, HI):
    col_ref = col_alt = 0
    bases_alt = []
    depth = 0
    for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_dup:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            depth += 1
            b = a.query_sequence[pr.query_position].upper()
            if a.query_name in alt_names and b != "T":
                pass
            if a.query_name in alt_names:
                col_alt += 1
                bases_alt.append(b)
            if b != "T" and a.query_name not in alt_names:
                col_ref += 1
    if col_alt >= 2:
        c = Counter(bases_alt)
        nonref_t = sum(v for k, v in c.items() if k != "T")
        print(f" pos {p+1} rel={p+1-POS1}: altReadsPresent={col_alt} bases={dict(c)} "
              f"(nonT among alt reads={nonref_t}) backgroundRefN={col_ref} depth={depth}")

bt.close(); bn.close()