#!/usr/bin/env python
"""Per-read mismatch pattern vs local consensus for the 8 tumor alt templates at
VAR0255 chr7:151467026 G>A. Confirms whether neighboring reverse-strand 'A'
errors in the window sit on the same templates as the candidate alt base.
Reads only alignments via bam_access; consensus derived from the reads themselves.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 151467025
WIN = 40

bam = bam_access.open_tumor()
# consensus per position in window from primary non-dup reads
counts = collections.defaultdict(collections.Counter)
perpos_strand = collections.defaultdict(collections.Counter)
for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
        continue
    for i, (p, b) in enumerate(zip(aln.get_reference_positions(),
                                   aln.query_sequence if not aln.is_reverse else None or aln.query_sequence)):
        pass
    positions = aln.get_reference_positions()
    seq = aln.query_sequence
    for pi, b in zip(positions, seq):
        counts[pi][b.upper()] += 1
        perpos_strand[pi][("rev" if aln.is_reverse else "fwd", b.upper())] += 1
consensus = {p: c.most_common(1)[0][0] for p, c in counts.items()}

# alt templates
by_name = collections.defaultdict(list)
for aln in bam.fetch(CHROM, POS0 - 400, POS0 + 400):
    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
        continue
    by_name[aln.query_name].append(aln)

print("consensus (window, 1-based):")
runs = []
prev = None
for p in sorted(consensus):
    if p < POS0 - WIN or p > POS0 + WIN:
        continue
    b = consensus[p]
    if b == prev:
        runs[-1][2] = p + 1
    else:
        runs.append([b, p + 1, p + 1])
        prev = b
print("  " + " | ".join(f"{b}:{a}-{c}" for b, a, c in runs))

print("\nalt templates: all mismatches vs consensus in a +/-40bp window")
for name, segs in sorted(by_name.items()):
    any_cov = False
    for aln in segs:
        if not (aln.reference_start <= POS0 < (aln.reference_end or 0) + 1):
            continue
        any_cov = True
        break
    if not any_cov:
        continue
    for aln in segs:
        if not (aln.reference_start <= POS0 < (aln.reference_end or 0) + 1):
            continue
        positions = aln.get_reference_positions()
        seq = aln.query_sequence
        mm = []
        for pi, b in zip(positions, seq):
            if pi == POS0:
                continue
            b = b.upper()
            refb = consensus.get(pi)
            if refb and b != refb and b in "ACGT":
                mm.append((pi + 1, b, refb, ("rev" if aln.is_reverse else "fwd"),
                           int(aln.query_qualities[seq.index(b)]) if aln.query_qualities else None))
        rev = aln.is_reverse
        # original-orientation substitution class for the candidate base
        print(f"{name} strand={'REV' if rev else 'FWD'} start={aln.reference_start+1} len={aln.query_length} "
              f"NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} nmm={len(mm)}")
        for m in mm:
            orig = None
            p, disp, refb, strand, bq = m
            # displayed -> original orientation base: if rev, displayed=complement(orig)
            comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
            o_disp = comp[disp] if rev else disp
            o_ref = comp[refb] if rev else refb
            print(f"    pos={p} displayed {disp} vs consensus {refb}  original-oriented ~ {o_ref}>{o_disp}  BQ={bq}")
bam.close()