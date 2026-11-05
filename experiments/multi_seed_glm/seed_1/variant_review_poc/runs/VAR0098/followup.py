#!/usr/bin/env python
"""Scratch follow-up analysis for VAR0098 (not a deliverable)."""
import sys, json
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
HALF = 30
ALT_NAMES = {"tumor": set(), "normal": set()}

def collect(bam, key):
    # one pass: pileup over window, gather per-read mismatch list + sequence walk
    cols = defaultdict(dict)  # refpos -> {qname: (base, first_read_flag)}
    first = True
    per_read = defaultdict(list)
    for col in bam.pileup("chr3", POS0 - HALF, POS0 + HALF + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < POS0 - HALF or p > POS0 + HALF:
            continue
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                bases.append((aln.query_name, None))
                continue
            bases.append((aln.query_name, aln.query_sequence[pr.query_position].upper()))
            if p == POS0 and aln.query_sequence[pr.query_position].upper() == "A":
                ALT_NAMES[key].add(aln.query_name)
        modal = Counter(b for _, b in bases if b).most_common(1)[0][0]
        for qn, b in bases:
            if b is not None and b != modal:
                per_read[qn].append((p, b, modal))
    return per_read

def ref_context(bam):
    ctx = {}
    for col in bam.pileup("chr3", POS0 - 20, POS0 + 21, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if POS0 - 20 <= p <= POS0 + 20:
            cs = [pr.alignment.query_sequence[pr.query_position].upper()
                  for pr in col.pileups if pr.query_position is not None
                  and not pr.alignment.is_secondary and not pr.alignment.is_supplementary
                  and pr.alignment.query_sequence is not None]
            if cs:
                ctx[p] = Counter(cs).most_common(1)[0][0]
    return ctx

out = {}
for key, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    per_read = collect(bam, key)
    ctx = ref_context(bam)
    bam.close()
    ctx10 = "".join(ctx.get(p, "N") for p in range(POS0 - 20, POS0 + 21))
    # per-read mismatch profiles, split alt vs ref-site reads
    alt_prof, ref_prof = [], []
    for qn, mm in per_read.items():
        entry = dict(n=len(mm), positions=[(p - POS0, b, m) for p, b, m in mm])
        (alt_prof if qn in ALT_NAMES[key] else ref_prof).append(entry)
    print(f"== {key} ==")
    print("context-21bp:", ctx10, f"(pos = {POS0-20+1}..{POS0+21}, variant at index 21)")
    alt_mm_read_ct = sum(1 for e in alt_prof if e["n"] > 0)
    ref_mm_read_ct = sum(1 for e in ref_prof if e["n"] > 0)
    print(f"reads covering locus: alt={len(alt_prof)}, ref={len(ref_prof)}")
    print(f"alt reads with >=1 other mismatch in +/-30bp: {alt_mm_read_ct}/{len(alt_prof)}; ref: {ref_mm_read_ct}/{len(ref_prof)}")
    # mismatch position frequency among alt reads
    pos_ct = Counter()
    for e in alt_prof:
        for p, b, m in e["positions"]:
            pos_ct[(p, b)] += 1
    print("alt-read mismatch (offset, base) counts:", dict(sorted(pos_ct.items(), key=lambda x: (x[0][0], x[0][1]))))
    pos_ct_r = Counter()
    for e in ref_prof:
        for p, b, m in e["positions"]:
            pos_ct_r[(p, b)] += 1
    print("ref-read mismatch (offset, base) counts:", dict(sorted(pos_ct_r.items(), key=lambda x: (x[0][0], x[0][1]))))
    # how many alt reads share the SAME set of mismatch offsets (haplotype signature)
    sig = Counter()
    for e in alt_prof:
        if e["n"]:
            sig[tuple(sorted(p for p, _, _ in e["positions"]))] += 1
    print("alt reads sharing identical mismatch-offset sets:", dict(sig))
    # G>A only mismatches?
    ga = sum(1 for e in alt_prof for p, b, m in e["positions"] if m == "G" and b == "A")
    tot = sum(len(e["positions"]) for e in alt_prof)
    print(f"alt-read mismatches that are also G>A: {ga}/{tot}")
    # alt ref-site reads overlapping locus only (depth at the exact locus)
    print()