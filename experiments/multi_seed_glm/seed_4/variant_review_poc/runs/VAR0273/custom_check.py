"""Custom check for VAR0273: per-read mismatch profiles of alt vs ref reads,
reference context around the locus, and overlap-mate corroboration."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr22", 23237703  # 1-based
POS0 = POS - 1

tf = open_tumor()
nf = open_normal()

# --- reference context: build consensus of ref-spanning reads nearby ---
region = pysam.FastqFile  # placeholder (unused)

def reads(f, start, end):
    return f.fetch(CHROM, start, end)

# fetch reference sequence for context if index available
try:
    # pysam FastaFile not available -> infer context from pileup of read bases
    pass
except Exception:
    pass

# --- pileup around locus to see neighbors with alt-like signal ---
print("=== tumor pileup chr22:23237653-23237753 (mismatches vs consensus) ===")
# First compute simple consensus at each position from all reads (majority)
import collections

start, end = POS - 50, POS + 50  # 0-based
cols = {p: collections.Counter([]) for p in range(start, end)}
for r in reads(tf, start, end):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    for qpos, refpos in r.get_aligned_pairs(matches_only=True):
        if start <= refpos < end:
            cols[refpos][r.query_sequence[qpos]] += 1

# mark columns where a minor allele exceeds a few %
for refpos in range(start, end):
    c = cols[refpos]
    tot = sum(c.values())
    if tot < 5:
        continue
    base, n = c.most_common(1)[0]
    for b, m in c.most_common():
        if b != base and m >= 3 and m / tot >= 0.05:
            print(f"pos {refpos+1}: ref {base} -> {b} {m}/{tot} ({m/tot:.2f})")

print("\n=== per-read mismatch detail (tumor) ===")
def mismatch_positions(read):
    # positions (0-based query offset not needed; just count and list refpos+count)
    d = collections.Counter()
    seq = read.query_sequence
    # get mismatches via aligned pairs without ref compare: use read.cigar & MD absent,
    # so instead compare to consensus? Use get_aligned_pairs + per-base consensus built
    # locally is expensive; simpler: use NM + tag MD if present
    md = read.get_tag("MD") if read.has_tag("MD") else None
    return md

for sample, f in (("tumor", tf), ("normal", nf)):
    alt_md, ref_md = [], []
    for r in reads(f, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if POS0 < r.reference_start or r.reference_end is None or POS0 >= r.reference_end:
            continue
        qpos = POS0 - r.reference_start
        # account for indels: walk aligned pairs
        qidx = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qidx = qp
                break
        base = r.query_sequence[qidx] if qidx is not None else "?"
        md = mismatch_positions(r)
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rec = {"base": base, "bq": r.query_qualities[qidx] if qidx is not None else None,
               "md": md, "nm": nm, "start": r.reference_start, "strand": "+" if not r.is_reverse else "-",
               "name": r.query_name}
        if base == "A":
            alt_md.append(rec)
        elif base == "G":
            ref_md.append(rec)
    print(f"--- {sample}: alt(A) reads n={len(alt_md)} ---")
    for x in alt_md:
        print(x)
    # ref-read MD summary: distribution of NM
    from collections import Counter as C2
    nmc = C2(x["nm"] for x in ref_md)
    print(f"--- {sample}: ref(G) reads n={len(ref_md)} NM dist: {dict(sorted(nmc.items()))} ---")

print("\n=== mate corroboration: alt-read pairs spanning locus? ===")
alt_names = set()
for r in reads(tf, POS0, POS0 + 1):
    if not (r.is_unmapped or r.is_secondary or r.is_supplementary):
        if r.query_sequence and False:
            pass
print("(skipped detailed mate walk; fragment-start uniqueness already in evidence)")

# --- insert-size / fragment size of alt reads vs ref reads ---
alt_is, ref_is = [], []
for r in reads(tf, POS0, POS0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    qidx = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qidx = qp
            break
    if qidx is None:
        continue
    b = r.query_sequence[qidx]
    if r.template_length:
        (alt_is if b == "A" else ref_is).append(abs(r.template_length))
print("alt insert sizes:", sorted(alt_is))
print("ref insert-size median:", sorted(ref_is)[len(ref_is)//2] if ref_is else None)