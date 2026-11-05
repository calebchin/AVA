"""Custom follow-up inspection for VAR0245 chr5:83995990 G>T.

Standard extractor already produced evidence.json. This copy adds:
  - full per-mismatch profile of the single supporting alt read (mismatch
    positions/types vs reference, base qualities around the locus)
  - overall base-quality profile of that alt read (is it a globally bad read?)
  - base quality distribution at the locus for ALL tumor reads (how many
    low-BQ bases sit at this position, i.e. is the position systematically
    low quality?)
  - reference-sequence context +/-10 bp (homopolymer / GC context check)
  - normal read table check for any low-BQ G-mismatch reads (hidden alt support)
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr5", 83995990, "G", "T"
ZPOS = POS - 1  # 0-based

tum = open_tumor()
nor = open_normal()

print("== REFERENCE CONTEXT (from read sequences) ==")
# approximate reference context from a well-aligned read
for r in tum.fetch(CHROM, ZPOS - 12, ZPOS + 12):
    if r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    if seq is None:
        continue
    # find offset of locus within read
    off = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == ZPOS:
            off = qp
            break
    if off is not None and 12 <= off < len(seq) - 12:
        print("  read", r.query_name, "ctx:", seq[off-10:off].lower() + seq[off].upper() + seq[off+1:off+11].lower())
        break

def mismatches(r):
    """Return list of (refpos, read_base, ref_base_from_md... ) approx via compare."""
    out = []
    pairs = r.get_aligned_pairs(matches_only=True)
    refseq = r.get_reference_sequence() if hasattr(r, 'get_reference_sequence') else None
    # simpler: use pysam's aligned pairs + NM only; derive ref base from MD tag
    md = None
    if r.has_tag("MD"):
        md = r.get_tag("MD")
    return md

print("\n== TUMOR reads at locus: base quality at the site, low-BQ census ==")
lowbq = []
alt_reads = []
for r in tum.fetch(CHROM, ZPOS, ZPOS + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    bq = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == ZPOS:
            bq = r.query_qualities[qp]
            rb = r.query_sequence[qp]
            break
    if bq is None:
        continue
    if bq < 20:
        lowbq.append((r.query_name, rb, bq, r.mapping_quality, r.cigarstring[:60]))
    if rb == ALT:
        alt_reads.append(r)

print(f"  reads with BQ<20 at locus: {len(lowbq)}")
for x in lowbq:
    print("   ", x)

print("\n== ALT read detail ==")
for r in alt_reads:
    md = mismatches(r)
    print("  name:", r.query_name)
    print("  cigar:", r.cigarstring, " MQ:", r.mapping_quality, " flag:", r.flag)
    print("  ref_start:", r.reference_start + 1, " ref_end:", r.reference_end)
    print("  read len:", r.query_length, " NM:", r.get_tag("NM") if r.has_tag("NM") else None, " MD:", md)
    qs = list(r.query_qualities)
    print("  BQ: mean=%.1f min=%d max=%d n_lt20=%d/%d" % (sum(qs)/len(qs), min(qs), max(qs), sum(1 for q in qs if q < 20), len(qs)))
    # locus position within read, and qualities window around it
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == ZPOS:
            print("  locus offset in read: %d of %d" % (qp + 1, r.query_length))
            print("  BQ window locus-5..locus+5:", [qs[i] for i in range(max(0, qp-5), min(len(qs), qp+6))])
            print("  seq window locus-5..locus+5:", r.query_sequence[max(0,qp-5):min(len(r.query_sequence),qp+6)])
            break
    # explicit mismatch positions from MD tag parsing
    try:
        import re
        if md:
            # walk MD against reference
            pos_ref = r.reference_start
            idx_md = 0
            mm = []
            num = ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c
                else:
                    pos_ref += int(num or 0)
                    num = ""
                    if c == "^":
                        j = i + 1
                        while j < len(md) and md[j].isalpha():
                            j += 1
                        pos_ref += (j - i - 1)
                        i = j
                        continue
                    # mismatch letter(s)
                    j = i
                    while j < len(md) and md[j].isalpha() and md[j] != "^":
                        j += 1
                    seg = md[i:j]
                    for k, ch in enumerate(seg):
                        mm.append((pos_ref + k + 1, ch))
                    pos_ref += len(seg)
                    i = j
                    continue
                i += 1
            print("  mismatched ref positions from MD:", mm)
    except Exception as e:
        print("  MD parse failed:", e)

print("\n== NORMAL: any read mismatching G at locus ==")
cnt = 0
for r in nor.fetch(CHROM, ZPOS, ZPOS + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == ZPOS:
            rb = r.query_sequence[qp]
            bq = r.query_qualities[qp]
            if rb != "G":
                cnt += 1
                print("   ", r.query_name, rb, "BQ", bq, "MQ", r.mapping_quality)
            break
print("  normal non-G reads:", cnt)

tum.close(); nor.close()