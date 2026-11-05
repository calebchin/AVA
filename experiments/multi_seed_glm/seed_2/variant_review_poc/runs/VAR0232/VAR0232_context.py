#!/usr/bin/env python3
"""Second custom check for VAR0232: local error context.
 - reference sequence window around chr12:16734413 reconstructed from ref-supporting reads
 - positions of other mismatches on alt reads (clustered local error?) vs ref reads
 - forward-strand alt count at +/- 4bp window (does G appear on fwd strand nearby?)
"""
import sys, re, collections, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr12', 16734413
idx0 = POS - 1
WINDOW = 25

def parse_ops(cig):
    return [(int(n), op) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cig or '')]

def full_profile(read):
    """returns dict refpos->(base,bq) for M/X ops, plus softclip lengths"""
    ops = parse_ops(read.cigarstring)
    seq, qual = read.query_sequence, read.query_qualities
    qi = 0
    rp = read.reference_start
    prof = {}
    scL = scR = 0
    for k, (n, op) in enumerate(ops):
        if op in 'M=X':
            for off in range(n):
                if seq and qi + off < len(seq):
                    prof[rp + off] = (seq[qi + off], qual[qi + off] if qual and qi + off < len(qual) else 0, seq[qi + off].upper())
            rp += n; qi += n
        elif op in 'IS':
            qi += n
            if k == 0: scL = n
            elif k == len(ops) - 1: scR = n
        elif op in 'DN':
            rp += n
    return prof, scL, scR

def analyze(label, opener):
    sam = opener()
    alt_mm, ref_mm = [], []
    fwd_window = []  # per-bp base counts on FORWARD-strand reads
    refreads = []
    for r in sam.fetch(CHROM, idx0 - WINDOW, idx0 + WINDOW):
        if r.is_secondary or r.is_supplementary: continue
        # alignment to our position?
        prof, scL, scR = full_profile(r)
        bp = prof.get(idx0)
        if not bp: continue
        base, bq, _ = bp
        strand = '-' if r.is_reverse else '+'
        alt = base.upper() == 'G'
        # mismatch profile vs ref (approximate: compare to consensus later)
        record = dict(name=r.query_name, alt=alt, strand=strand, reads_pos=r.reference_start, scL=scL, scR=scR, mapq=r.mapping_quality,
                      mism=[])
        if alt:
            # mismatches: any non-matching base within the read against local consensus is hard w/o ref; use NM as given
            alt_mm.append(record)
        else:
            if base.upper() == 'A' and strand == '+':
                refreads.append(record)
        # forward-strand window bases
        if strand == '+':
            for rp2, (b, bq2, _) in prof.items():
                if abs(rp2 - idx0) <= WINDOW:
                    fwd_window.append((rp2, b.upper(), bq2))
    sam.close()
    # window base composition on fwd strand, per offset
    counts = collections.defaultdict(lambda: collections.Counter())
    for rp2, b, bq2 in fwd_window:
        counts[rp2 - idx0][b] += 1
    print(f"--- {label} forward-strand per-offset base counts (offset={-WINDOW}..{WINDOW}); offset 0 is candidate ---")
    for off in sorted(counts):
        if off in (-2, -1, 0, 1, 2) or counts[off]['G'] > 0:
            print(f"  offset {off:+d}: {dict(counts[off])}")
    print(f"  alt_reads={len(alt_mm)}")
    for x in alt_mm:
        print(f"    {x['name']} strand={x['strand']} reads_pos={x['reads_pos']} mapq={x['mapq']} scL={x['scL']} scR={x['scR']}")
    # consensus sequence around position from ALL records in alt/ref sets (any read base at each offset, majority)
    return alt_mm

print("=== TUMOR ===")
analyze('TUMOR', open_tumor)
print()
print("=== NORMAL ===")
analyze('NORMAL', open_normal)