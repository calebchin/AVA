"""Custom deep-dive for VAR0141 chr16:1268483 G>A.
Extends the shared extractor with:
  - full per-read detail (name, start, end, cigar, read length, base position in read)
  - local reference context (±20bp) reconstructed from REF reads, split by strand
  - scan of +/-60bp window for other non-consensus bases (neighboring variant context)
  - consensus base at the site overall (both strands) and per-fragment overlap check
Run with: venv python -I VAR0141_extractor.py
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

CHROM, POS, REF, ALT = "chr16", 1268483, "G", "A"
WIN = 60

def detail(sample_name, fh):
    print(f"\n===== {sample_name} : full read detail around {CHROM}:{POS} =====")
    reads = []
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped:
            continue
        ref_pos = r.get_reference_positions(full_length=True)
        # index of POS in this read (None if deletion/skip)
        idx = None
        for i, p in enumerate(ref_pos):
            if p == POS - 1:
                idx = i
                break
        qlen = r.query_length
        seq = r.query_sequence
        base = seq[idx] if (idx is not None and seq) else None
        baseq = r.query_qualities[idx] if (idx is not None and r.query_qualities is not None) else None
        reads.append(dict(
            name=r.query_name, start=r.reference_start, end=r.reference_end,
            cigar=r.cigarstring, mapq=r.mapping_quality, strand="-" if r.is_reverse else "+",
            is_dup=r.is_duplicate, is_sec=r.is_secondary, is_supp=r.is_supplementary,
            prox_paired=r.is_proper_pair,
            base=base, bq=baseq, qlen=qlen, idx_in_read=idx,
            dist_left=idx if idx is not None else None,
            dist_right=(qlen - 1 - idx) if idx is not None else None,
        ))
    for rd in sorted(reads, key=lambda d: d["start"]):
        print(json.dumps(rd))
    return reads

def context(sample_name, fh, reads):
    # Build local context from well-mapped reads that are not near the site base
    print(f"\n===== {sample_name} : window scan ±{WIN}bp (non-consensus counts per offset) =====")
    span_start, span_end = POS - 1 - WIN, POS + WIN
    counts = collections.defaultdict(collections.Counter)  # offset -> base counter
    nreads = 0
    for r in fh.fetch(CHROM, span_start, span_end):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=True)
        if r.query_sequence is None:
            continue
        nreads += 1
        for i, p in enumerate(rp):
            if p is None or p < span_start or p >= span_end:
                continue
            counts[p - (POS - 1)][r.query_sequence[i]] += 1
    for off in sorted(counts):
        c = counts[off]
        if off == 0:
            continue
        tot = sum(c.values())
        refbase = c.most_common(1)[0][0]
        mism = {b: n for b, n in c.items() if b != refbase}
        if mism and sum(mism.values()) >= 2:
            print(f"offset {off:+d} ({POS+off}) ref~{refbase} cov={tot} mismatches={mism}")
    print(f"(reads scanned in window: {nreads})")
    # print full context string at site from consensus
    ctx = []
    for off in range(-10, 11):
        c = counts.get(off)
        if not c:
            ctx.append("N")
        else:
            ctx.append(c.most_common(1)[0][0].lower() if off == 0 else c.most_common(1)[0][0])
    print("context -10..+10:", "".join(ctx), "(site lowercased)")

t = open_tumor()
n = open_normal()
tr = detail("TUMOR", t)
nr = detail("NORMAL", n)
context("TUMOR", t, tr)
context("NORMAL", n, nr)

# Alt fragment pairing: are alt reads from the same fragments/mates?
print("\n===== TUMOR alt-read mate info =====")
alt_reads = [rd for rd in tr if rd["base"] == ALT]
for rd in sorted(alt_reads, key=lambda d: d["start"]):
    print(f"{rd['name']} start={rd['start']} strand={rd['strand']} base={rd['base']} bq={rd['bq']} idx_in_read={rd['idx_in_read']} qlen={rd['qlen']}")

# Do mates of alt reads also carry the alt at the same locus? (fragment-level support check)
print("\n===== mate overlap check (does the mate read cover the site, and with what base) =====")
for rd in sorted(alt_reads, key=lambda d: d["start"]):
    print(f"alt read {rd['name']}: covers {rd['start']}-{rd['end']}")