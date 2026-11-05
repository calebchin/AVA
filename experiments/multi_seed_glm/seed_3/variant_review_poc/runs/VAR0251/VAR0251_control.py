"""Control check: end_dist distribution for REF vs ALT tumor reads, plus
strand-normalized VAF, and neighbor-position mismatch context in the same reads.
"""
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr9", 61533648, "T", "G"
tum = open_tumor()

ref_ed, alt_ed = [], []
fwd_ref = rev_ref = fwd_alt = rev_alt = 0
for r in tum.fetch(CHROM, POS - 1, POS):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    seq, quals = r.query_sequence, r.query_qualities
    if not seq:
        continue
    off = None
    for qp, rp in r.get_aligned_pairs():
        if rp == POS - 1 and qp is not None:
            off = qp
            break
    if off is None:
        continue
    # distance from the alignment end (right for +, left for -)
    ed = r.query_alignment_end - 1 - off if not r.is_reverse else off - r.query_alignment_start
    b = seq[off]
    if b == ALT:
        alt_ed.append(ed)
        if r.is_reverse:
            rev_alt += 1
        else:
            fwd_alt += 1
    elif b == REF:
        ref_ed.append(ed)
        if r.is_reverse:
            rev_ref += 1
        else:
            fwd_ref += 1

import statistics as st
def summ(name, xs):
    xs = sorted(xs)
    print(f"{name}: n={len(xs)} min={xs[0] if xs else None} med={st.median(xs) if xs else None} "
          f"max={xs[-1] if xs else None} hist<=10:{sum(1 for x in xs if x<=10)} <=20:{sum(1 for x in xs if x<=20)} <=30:{sum(1 for x in xs if x<=30)}")
    print("   vals:", xs)

summ("REF end_dist", ref_ed)
summ("ALT end_dist", alt_ed)
print(f"strand: ref f/r={fwd_ref}/{rev_ref}  alt f/r={fwd_alt}/{rev_alt}")
print(f"VAF fwd only: {fwd_alt}/{fwd_alt+fwd_ref} = {fwd_alt/(fwd_alt+fwd_ref):.3f}")
print(f"VAF rev only: {rev_alt}/{rev_alt+rev_ref} = {rev_alt/(rev_alt+rev_ref):.3f}")

# mismatch profile of alt reads vs ref reads within +/-25bp window
def mismatch_profile(r):
    n = 0
    for (qp, rp), (rb, qb) in zip(r.get_aligned_pairs(matches_only=True), []):
        pass
    return n

# per-position mismatch rate in flanks for alt vs ref reads
flank = Counter()
for side, sel in (("ref", lambda b, r: b == REF and r.mapping_quality >= 20),
                  ("alt", lambda b, r: b == ALT and r.mapping_quality >= 20)):
    cnt = Counter()
    tot = Counter()
    for r in tum.fetch(CHROM, POS - 51, POS + 50):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_reverse:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        if not seq:
            continue
        off = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS - 1 and qp is not None:
                off = qp
                break
        if off is None:
            continue
        if not sel(seq[off], r):
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or not (POS - 6 <= rp + 1 <= POS + 5):
                continue
            tot[rp + 1] += 1
            if seq[qp] != REF and rp + 1 != POS:  # vs candidate ref base at flank? use read consensus below
                pass
    print(side, "flank span done", len(tot))
print("(flank mismatch profile skipped: no reference fasta; compare alt vs ref read NM instead)")

# NM distribution comparison
nm_ref, nm_alt = [], []
for r in tum.fetch(CHROM, POS - 1, POS):
    if r.is_secondary or r.is_supplementary or r.is_unmapped or not r.query_sequence:
        continue
    off = None
    for qp, rp in r.get_aligned_pairs():
        if rp == POS - 1 and qp is not None:
            off = qp
            break
    if off is None:
        continue
    b = seq = r.query_sequence
    b = b[off]
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    if nm is not None:
        (nm_alt if b == ALT else nm_ref).append(nm)
print("NM ref:", sorted(nm_ref))
print("NM alt:", sorted(nm_alt))
tum.close()