#!/usr/bin/env python
"""Custom read-level exploration for VAR0259 chr2:54913691 G>T (my own copy)."""
import os, sys
from collections import Counter
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr2", 54913690, "G", "T"
FLAG_OFF = 4 | 256 | 1024 | 2048  # unmapped, secondary, dup, supp

def mism(aln):
    """List (ref_pos0, ref_base, read_base, bq) for mismatches vs ref... crude: uses MD if present."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    # parse MD
    pos = aln.reference_start
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        else:
            n = int(num) if num else 0
            num = ""
            pos += n
            if c == "^":
                j = i + 1
                dele = ""
                while j < len(md) and md[j].isalpha():
                    dele += md[j].upper()
                    j += 1
                pos += len(dele)
                i = j
                continue
            # mismatch: read base(s)
            j = i
            while j < len(md) and md[j].isalpha():
                rb = md[j].upper()
                qpos = aln.get_reference_positions().index(pos) if False else None
                j += 1
                pos += 1
            # simpler: use query
        i += 1
    return out

def mismatch_list(aln):
    """Return list of (refpos0, refbase, readbase, bq) using MD + query."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    refpos = {p: i for i, p in enumerate(aln.get_reference_positions(full_length=True))}
    out = []
    pos = aln.reference_start
    i = 0; num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if num:
            pos += int(num); num = ""
        if c == "^":
            j = i + 1
            dele = ""
            while j < len(md) and md[j].isalpha():
                dele += md[j].upper(); j += 1
            pos += len(dele)
            i = j
            continue
        qpos = aln.get_reference_positions(full_length=True).index(pos) if pos in refpos else None
        rb = md[i].upper()
        if qpos is not None and aln.query_sequence is not None:
            readb = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            if readb != rb:
                out.append((pos, rb, readb, bq))
        pos += 1
        i += 1
    if num:
        pos += int(num)
    return out

def inspect(bam, label):
    print(f"===== {label} =====")
    alt_reads, ref_reads = [], []
    reads_here = []
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            pass  # keep duplicates visible with flag
        if not (aln.reference_start <= POS0 < aln.reference_end or (aln.reference_end is None)):
            # still track window for context
            pass
        if aln.reference_start <= POS0 < (aln.reference_end or aln.reference_start):
            bp = aln.get_reference_positions(full_length=True)
            qpos = bp.index(POS0) if POS0 in bp else None
            base = aln.query_sequence[qpos].upper() if qpos is not None else None
            bq = aln.query_qualities[qpos] if qpos is not None and aln.query_qualities is not None else None
            info = dict(name=aln.query_name, start=aln.reference_start, end=aln.reference_end,
                        rev=aln.is_reverse, dup=aln.is_duplicate, mapq=aln.mapping_quality,
                        base=base, bq=bq, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                        flag=aln.flag, matepos=aln.next_reference_start)
            reads_here.append((base, info, mismatch_list(aln)))
    print(f"primary reads spanning locus: {len(reads_here)}; dup count {sum(i['dup'] for _,i,_ in reads_here)}")
    bases = Counter(b for b, _, _ in reads_here)
    print("base counts:", dict(bases))
    fwd = [i for b, i, _ in reads_here if not i['rev']]
    rev = [i for b, i, _ in reads_here if i['rev']]
    print(f"fwd={len(fwd)} rev={len(rev)}   fwd_alt={sum(1 for b,i,_ in reads_here if b==ALT and not i['rev'])} rev_alt={sum(1 for b,i,_ in reads_here if b==ALT and i['rev'])}")
    print("--- ALT reads detail ---")
    for b, info, mm in reads_here:
        if b == ALT:
            print(info, "mismatches:", mm)
    print("--- REF reads: mismatch pattern (ref pos -> bases) ---")
    refmm = Counter()
    ref_nm = []
    for b, info, mm in reads_here:
        if b == REF:
            ref_nm.append(info['nm'])
            for p, rb, readb, bq in (mm or []):
                refmm[(p, readb)] += 1
    import statistics as st
    if ref_nm:
        print("ref NM: mean %.2f median %s min %s max %s" % (st.mean(ref_nm), st.median(ref_nm), min(ref_nm), max(ref_nm)))
    for (p, readb), c in sorted(refmm.items(), key=lambda x: -x[1])[:12]:
        print(f"  refread mismatch refpos {p} refbase->read {readb} x{c}  (offset {p-POS0:+d})")
    # window context: mismatch density across +-15bp among reads covering each pos
    print("--- window context: non-ref allele counts per position +-15bp ---")
    for dp in range(-15, 16):
        p = POS0 + dp
        cnt = Counter()
        for aln in bam.fetch(CHROM, p, p + 1):
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            bp = aln.get_reference_positions(full_length=True)
            if p not in bp:
                continue
            q = bp.index(p)
            cnt[aln.query_sequence[q].upper()] += 1
        tot = sum(cnt.values())
        top = cnt.most_common()
        if tot and (len([k for k,v in top]) > 1 or (ALT not in [k for k, v in top])):
            print(f"  {p} (+{dp}): {dict(top)} depth={tot}")

for path, label in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    inspect(path, label)