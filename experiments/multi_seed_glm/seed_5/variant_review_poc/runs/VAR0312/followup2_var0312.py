#!/usr/bin/env python
"""Concise follow-up: alt-read MD/mismatch/bases at the candidate and the
adjacent position, neighborhood deviation scan, duplicate-read identity."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 81846098
POS0 = POS1 - 1


def md_positions(aln):
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    out = []
    if not md:
        return out, None
    i, off, num = 0, 0, ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c in "ACGTN":
            off += int(num or 0); num = ""
            out.append((off, c)); off += 1; i += 1; continue
        if c == "^":
            j = i + 1
            while j < len(md) and md[j] in "ACGTN":
                j += 1
            out.append((off, "^" + md[i + 1:j])); i = j; continue
        i += 1
    return out, md


def rmap(a):
    return {r: q for q, r in a.get_aligned_pairs() if q is not None and r is not None}


bt = bam_access.open_tumor()
bn = bam_access.open_normal()

print("== ALL reads carrying ALT T at candidate (incl duplicates) ==")
for a in bt.fetch(CHROM, POS0, POS0 + 1):
    if a.reference_start <= POS0 < a.reference_end and not (a.is_secondary or a.is_supplementary):
        rm = rmap(a)
        qi = rm.get(POS0)
        if qi is None or not a.query_sequence:
            continue
        b = a.query_sequence[qi].upper()
        if b != "T":
            continue
        qadj = rm.get(POS0 - 1)
        b_adj = bq_adj = None
        if qadj is not None and a.query_qualities:
            b_adj = a.query_sequence[qadj].upper()
            bq_adj = int(a.query_qualities[qadj])
        bq_c = int(a.query_qualities[qi]) if a.query_qualities else None
        md, mdstr = md_positions(a)
        cigar = "".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in (a.cigartuples or []))
        print(f"{'DUP' if a.is_duplicate else 'PRI'} {a.query_name[:7]}:{a.query_name[-10:]} rev={a.is_reverse} "
              f"start={a.reference_start+1} len={a.query_length} cigar={cigar} mapq={a.mapping_quality} "
              f"NM={a.get_tag('NM') if a.has_tag('NM') else None}")
        print(f"    base@site base={b} bq={bq_c}; adjacent-1bp base={b_adj} refbase=G bq={bq_adj} "
              f"(rel -1)")
        print(f"    MD={mdstr} mismatch_refcoords={[a.reference_start+o+1 for o,_ in md]} "
              f"rel_to_site={[a.reference_start+o+1-POS1 for o,_ in md]}")

print()
print("== pileup at rel -1 (81846097, ref G) and the site (81846098, ref C) ==")
for label, p0 in (("site -0", POS0), ("adj -1 (81846097 refG)", POS0 - 1), ("adj -2 (81846096)", POS0 - 2), ("adj +1 (81846099)", POS0 + 1)):
    ct, cn = Counter(), Counter()
    for bam, counter in ((bt, ct), (bn, cn)):
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                counter[a.query_sequence[pr.query_position].upper()] += 1
    print(f" {label}  TUMOR={dict(ct)}  NORMAL={dict(cn)}")

print()
print("== scan +-150: any site where >=2 alt reads carry the SAME non-ref base ==")
alt_names = set()
for a in bt.fetch(CHROM, POS0, POS0 + 1):
    rm = rmap(a)
    if a.reference_start <= POS0 < a.reference_end and rm.get(POS0) is not None and not (a.is_secondary or a.is_supplementary):
        if a.query_sequence[rm[POS0]].upper() == "T":
            alt_names.add(a.query_name)
for p in range(max(0, POS0 - 150), POS0 + 151):
    per = {}
    others = Counter()
    for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            if a.query_name in alt_names:
                per[a.query_name[-10:]] = b
            else:
                others[b] += 1
    nonref = [n for n, b in per.items() if b != "T"]
    if len(nonref) >= 2:
        refbase = "G" if p == POS0 - 1 else ("C" if p == POS0 else "?")
        print(f" pos={p+1} rel={p+1-POS1} ref={refbase} altReadBases={per} bgBases={dict(others)}")

bt.close(); bn.close()