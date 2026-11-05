#!/usr/bin/env python
"""Clean final evidence pass. Correct model (SAM spec):
- query_sequence (SEQ) is stored in REFERENCE orientation for reverse reads, so
  SEQ[i] IS the reference-strand observed base for any read at aligned column i.
- Walk cigar explicitly: for M/=/X blocks emit (ref0, SEQ[i], BQ[i]).
Pileups at three key positions, strand-stratified; reference reconstructed from an
unclipped 55M read's get_reference_sequence(); full mismatch profile of the 4 alt reads."""
import sys, json
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

SITES = (17903630, 17903631, 17903632, 17903638)  # 1-based

def walk(aln):
    """yield (ref0, base, bq) for every aligned base via explicit cigar walk."""
    ref0 = aln.reference_start
    i = 0
    for op, ln in aln.cigartuples:
        if op in (4, 5):  # S/H
            i += ln
        elif op == 2:     # D
            ref0 += ln
        elif op == 3:     # N
            ref0 += ln
        else:             # M/=/X
            for _ in range(ln):
                yield (ref0, aln.query_sequence[i].upper(),
                       int(aln.query_qualities[i]) if aln.query_qualities else -1)
                i += 1; ref0 += 1

def run(label, opener):
    bam = opener()
    print("="*22, label, "="*22)
    piles = {s: {"F": defaultdict(list), "R": defaultdict(list)} for s in SITES}
    alt = []  # reads with G at candidate site 17903638
    for aln in bam.fetch("chr17", 17903628, 17903642):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        for ref0, b, bq in walk(aln):
            p1 = ref0 + 1
            if p1 in piles:
                piles[p1]["R" if aln.is_reverse else "F"][b].append(bq)
            if p1 == 17903638 and b == "G":
                alt.append(aln)
    def fmt(d, k):
        v = d.get(k, [])
        return f"{k}:{len(v)}(minBq{min(v) if v else '-'}..{max(v) if v else '-'})"
    for s in SITES:
        p = piles[s]
        f = " ".join(fmt(p["F"], k) for k in "ACGT")
        r = " ".join(fmt(p["R"], k) for k in "ACGT")
        print(f"  site 1-based {s}: F [{f}]   R [{r}]")
    print("  --- 4 alt (G) reads: full per-base mismatch profile vs own reference slice ---")
    seen = set()
    for aln in alt:
        key = (aln.reference_start, aln.cigarstring, aln.query_name)
        refseq = aln.get_reference_sequence()
        # ref slice starts at first ALIGNED base; walk handles soft clips: index into refseq
        # by aligned-base counter (not raw index)
        mis = []
        ai = 0
        i = 0
        ref0 = aln.reference_start
        for op, ln in aln.cigartuples:
            if op in (4, 5):
                i += ln
            elif op == 2:
                mis.append((ref0 + 1, "DEL", f"len{ln}"))
                ref0 += ln + 0
            else:
                for _ in range(ln):
                    rb = refseq[ai].upper() if ai < len(refseq) else "?"
                    ob = aln.query_sequence[i].upper()
                    bq = int(aln.query_qualities[i])
                    if rb != ob:
                        mis.append((ref0 + 1, rb, ob, bq))
                    ai += 1; i += 1; ref0 += 1
        frag = (aln.query_name, aln.is_read2)
        print(f"   {aln.query_name} read2={aln.is_read2} start={aln.reference_start+1} "
              f"cigar={aln.cigarstring} MQ={aln.mapping_quality}")
        print(f"     mismatches(1based,ref,obs,bq): {mis}")
        if key not in seen:
            seen.add(key)
    # group alt reads by fragment: mate (query_name minus /1,/2 style) uniqueness
    frags = defaultdict(list)
    for aln in alt:
        frags[aln.query_name].append((aln.reference_start + 1, aln.is_read2))
    print(f"  alt reads = {len(alt)}; unique query_names = {len(frags)}")
    for qn, lst in frags.items():
        print(f"    {qn}: {lst}")
    # reference sequence reconstruction from one clean unclipped forward read
    for aln in bam.fetch("chr17", 17903630, 17903635):
        if (not aln.is_reverse and aln.cigarstring == "55M"
                and aln.reference_start == 17903600):
            print(f"  REF slice (55M read, ref0 span): {aln.get_reference_sequence()}")
            break
    bam.close()

run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)
