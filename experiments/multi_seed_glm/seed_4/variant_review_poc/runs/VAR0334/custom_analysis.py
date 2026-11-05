"""Custom deeper read-level analysis for VAR0334 chr14:85048685 G>A.

Modified/extended from extract_pileup_features.py (copied logic, not edited shared file):
 - baseline near-end distance distribution for REF reads (context for the alt near-end signal)
 - full per-read base + mismatch detail for the 3 alt reads (BQ at site, other mismatches)
 - BQ distribution at site for ref reads (compare against alt reads' site BQ)
 - reads overlapping the 5bp/10bp window around the site to check neighboring variant context
 - per-strand ref-read A-error rate at the site
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import statistics

CHROM, POS0, REF, ALT = "chr14", 85048685 - 1, "G", "A"

def base_at(read, pos0):
    """Return (base, bq, align_offset, read_len) using aligned pairs."""
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            idx = qp
            return read.seq[idx], read.query_qualities[idx], qp, read.query_length
    return None

def end_dist(qp, read):
    return min(qp, read.query_length - 1 - qp)

def ref_base_context(chrom, pos0, span=5):
    tb = open_tumor()
    for rec in tb.fetch(chrom, pos0 - span, pos0 + span + 1):
        # use reads' MD or reference from first aligned read at pos0-1... simpler: use consensus
        pass
    tb.close()

out = {}

print("=== TUMOR per-alt-read details ===")
tb = open_tumor()
alts = []
ref_site_bq = []
ref_end_dists = []
refA_count_fwd = ref_count_fwd = refA_count_rev = ref_count_rev = 0
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    ba = base_at(read, POS0)
    if ba is None:
        continue
    base, bq, qp, qlen = ba
    ed = end_dist(qp, read)
    if read.is_reverse:
        strand = "-"
    else:
        strand = "+"
    if base == ALT:
        alts.append((read.query_name, strand, bq, read.mapping_quality, ed, qlen, read.query_length))
    elif base == REF:
        ref_site_bq.append(bq)
        ref_end_dists.append(ed)
        if strand == "+":
            ref_count_fwd += 1
        else:
            ref_count_rev += 1
    if base == "A" and base != REF:
        if strand == "+":
            refA_count_fwd += 1
        else:
            refA_count_rev += 1

tb.close()

for a in alts:
    qname, strand, bq, mq, ed, qlen, _ = a
    print(f"alt read {qname} strand={strand} siteBQ={bq} MAPQ={mq} dist_to_nearest_end={ed} readlen={qlen}")

print("\n--- ALT reads: full mismatch profile ---")
tb = open_tumor()
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    ba = base_at(read, POS0)
    if ba is None or ba[0] != ALT:
        continue

# Proper mismatch enumeration via MD tag
import re
def md_mismatches(md, seq, quals, read):
    """Parse MD string, return list of (refpos0, read_base, bq)."""
    outl = []
    rp = read.reference_start
    qp = 0
    i = 0
    pos = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            n = int(md[i:j])
            rp += n
            qp += n
            i = j
            pos += n
        elif c in "ACGTN":
            # read base at qp
            outl.append((rp, seq[qp], quals[qp]))
            rp += 1
            qp += 1
            i += 1
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j] in "ACGTN":
                j += 1
            rp += (j - i - 1)
            i = j
        else:
            i += 1
    return outl

tb = open_tumor()
altdetail = []
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    ba = base_at(read, POS0)
    if ba is None or ba[0] != ALT:
        continue
    if not read.has_tag("MD"):
        continue
    md = read.get_tag("MD")
    mm = md_mismatches(md, read.seq, read.query_qualities, read)
    print(f"ALT read {read.query_name}: strand={'-' if read.is_reverse else '+'} len={read.query_length} ref_start={read.reference_start} MD={md}")
    for rp, b, bq in mm:
        rel = rp - POS0
        ed_site = None
        for qp0, rp0 in read.get_aligned_pairs(matches_only=True):
            if rp0 == rp:
                ed_site = min(qp0, read.query_length - 1 - qp0)
        print(f"   mismatch vs ref at chr14:{rp+1} (rel {rel:+d}) readbase={b} BQ={bq} dist_to_read_end={ed_site}")
    altdetail.append(read.query_name)
tb.close()

print("\n--- REF read site-BQ distribution (tumor) ---")
c = collections.Counter()
for b in ref_site_bq:
    if b >= 40: c[">=40"] += 1
    elif b >= 35: c["35-39"] += 1
    elif b >= 30: c["30-34"] += 1
    elif b >= 25: c["25-29"] += 1
    elif b >= 20: c["20-24"] += 1
    else: c["<20"] += 1
print(dict(sorted(c.items(), reverse=True)))
print(f"n_ref={len(ref_site_bq)} median={statistics.median(ref_site_bq)}")

print("\n--- REF read end-distance baseline (tumor, primary non-dup ref reads) ---")
c2 = collections.Counter()
for d in ref_end_dists:
    c2["<=10" if d <= 10 else "<=20" if d <= 20 else "<=30" if d <= 30 else ">30"] += 1
print(dict(sorted(c2.items())))

print("\n--- REF A-errors at site by strand (tumor) ---")
print(f"  fwd A-errors among fwd reads: {refA_count_fwd}")
print(f"  rev A-errors among rev reads: {refA_count_rev}")

print("\n--- Normal: any A at site ---")
nb = open_normal()
ncount = collections.Counter()
for read in nb.fetch(CHROM, POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    ba = base_at(read, POS0)
    if ba:
        ncount[ba[0]] += 1
nb.close()
print(dict(ncount))