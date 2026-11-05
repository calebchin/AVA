#!/usr/bin/env python
"""Scratch 4: mate-disambiguated mismatch analysis."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
HALF = 200
COLS = [-30, -26, -25, 22, 40, 59]

for key, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # pass 1: consensus at every column in +-200
    col_counts = defaultdict(Counter)
    alns = [a for a in bam.fetch("chr3", POS0 - HALF, POS0 + HALF + 1)
            if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)
            and a.query_sequence is not None]
    # map: for each read, pair (refpos->query base) via get_aligned_pairs (match only)
    percol = defaultdict(Counter)
    perread_mm = {}
    readinfo = {}
    for a in alns:
        name2 = (a.query_name, a.is_reverse)
        pairs = a.get_aligned_pairs(matches_only=True)
        for rp, qp in pairs:
            if qp is None or qp >= len(a.query_sequence):
                continue
            b = a.query_sequence[qp].upper()
            percol[rp][b] += 1
    print("DEBUG alns:", len(alns))
    modal = {p: c.most_common(1)[0][0] for p, c in percol.items()}
    for a in alns:
        name2 = (a.query_name, a.is_reverse)
        mm = []
        locus_base = None
        for rp, qp in a.get_aligned_pairs(matches_only=True):
            if qp is None or qp >= len(a.query_sequence):
                continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities else None
            if rp == POS0:
                locus_base = b
                continue
            if modal.get(rp, b) != b:
                mm.append((rp - POS0, f"{modal[rp]}>{b}", bq))
        perread_mm[name2] = mm
        readinfo[name2] = dict(locus_base=locus_base, mapq=int(a.mapping_quality),
                               nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                               start=int(a.reference_start))
    print(f"== {key} ==")
    print("column consensus/counts:")
    for off in COLS:
        p = POS0 + off
        c = percol.get(p, Counter())
        print(f"  off {off:+d} (chr3:{p+1}): counts={dict(c)}  modal={modal.get(p)}")
    alt_reads = {n: r for n, r in readinfo.items() if r["locus_base"] == "A"}
    ref_reads = {n: r for n, r in readinfo.items() if r["locus_base"] == "G"}
    print(f"alt reads: {len(alt_reads)}, ref reads: {len(ref_reads)}")
    alt_mm_n = sum(1 for r in alt_reads.values() if r and perread_mm[n] for n in []) if False else None
    alt_with_mm = sum(1 for n, r in alt_reads.items() if perread_mm[n])
    ref_with_mm = sum(1 for n, r in ref_reads.items() if perread_mm[n])
    print(f"alt reads with extra mismatches: {alt_with_mm}/{len(alt_reads)}; ref: {ref_with_mm}/{len(ref_reads)}")
    frags = defaultdict(list)
    for n, r in alt_reads.items():
        frags[n[0]].append((n, perread_mm[n], r))
    # group by fragment; check overlap at mismatch columns between mates
    print("per alt fragment (mate-level):")
    for fn, lst in frags.items():
        for n, mm, r in sorted(lst, key=lambda x: x[2]["start"]):
            print(f"   {fn[-6:]} strand={'-' if n[1] else '+'} MQ={r['mapq']} NM={r['nm']} start={r['start']} mm={mm}")
    # check: for fragments where a mate carries an off=X mismatch, does the OTHER mate
    # also cover off=X? (if yes and it lacks the mismatch -> read-private, not molecular)
    print("read-private mismatch check (both mates overlap the mismatch column?):")
    for fn, lst in frags.items():
        if len(lst) != 2:
            continue
        (n1, mm1, r1), (n2, mm2, r2) = sorted(lst, key=lambda x: x[2]["start"])
        span1 = (r1["start"], r1["start"] + len(bam_access.read_seq_len if False else 0))
        for off in COLS:
            c1 = any(m[0] == off for m in mm1)
            c2 = any(m[0] == off for m in mm2)
            covers = []
            for (n, r) in ((n1, r1), (n2, r2)):
                al = alns[0]  # reconstruct spans from starts
            # use read start + observed coverage: approximate via ref_start and mate insert
            print(f"   {fn[-6:]} off{off:+d}: mate1={c1} mate2={c2}", end="")
            print()
    bam.close()
    # which reads (by locus base) carry the specific COLS mismatches
    for off in COLS:
        carriers = [n for n in list(alt_reads) + list(ref_reads) if any(m[0] == off for m in perread_mm[n])]
        kinds = Counter(readinfo[n]["locus_base"] for n in carriers)
        print(f"  off {off:+d}: carried by {len(carriers)} reads (locus-base mix {dict(kinds)})")