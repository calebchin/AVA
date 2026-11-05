"""Pass 2 for VAR0320: exact mismatch map of the single alt read vs the
per-base tumor consensus; corrected neighbor noise-floor counts."""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, SITE = "chr16", 19289714
bam = open_tumor()
SITE0 = SITE - 1
START, END = 19289670, 19289740  # small window

# 1) per-base consensus from ref-concordant reads across the window
counts = {}
tot = {}
for p in range(START, END + 1):
    counts[p] = {}
for r in bam.fetch(CHROM, START - 5, END + 5):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    qp = r.get_reference_positions(full_length=True)
    for i, p in enumerate(qp):
        if p is not None and START <= p <= END:
            b = r.query_sequence[i].upper()
            q = int(r.query_qualities[i])
            if b not in counts[p]:
                counts[p][b] = [0, 0]
            counts[p][b][0] += 1
            counts[p][b][1] += q
            tot[p] = tot.get(p, 0) + 1

consensus = {}
for p in sorted(counts):
    if p in tot and tot[p] >= 20:
        b, (n, q) = max(counts[p].items(), key=lambda kv: kv[1][0])
        consensus[p] = (b, n, tot[p])

print("consensus around locus:")
s = "".join(f"{p}:{consensus[p][0]}({consensus[p][1]}/{consensus[p][2]})" for p in sorted(consensus))
print(s)

# 2) the alt read: map every read base to ref and list disagreements vs consensus
alt = None
for r in bam.fetch(CHROM, SITE0, SITE0 + 1):
    if r.is_secondary or r.is_supplementary:
        continue
    if r.query_name == "K00139:315:HKKFGBBXX:1:2217:10206:48607":
        alt = r
if alt is not None:
    qp = alt.get_reference_positions(full_length=True)
    print("\nALT read mismatches vs consensus (ref1based refbase->readbase qual):")
    mm = []
    for i, p in enumerate(qp):
        if p is not None and START <= p <= END and p in consensus:
            rb = consensus[p][0].lower() if p == SITE0 else (
                consensus[p][0].upper() if p == SITE0 - 1 or p == SITE0 + 1 else consensus[p][0])
            rb = consensus[p][0]
            b = alt.query_sequence[i].upper()
            q = int(alt.query_qualities[i])
            if b != rb:
                mm.append((p + 1, rb, b, q, i))
    for m in mm:
        print("  ref%d %s>%s bq=%d (readidx %d)" % m)
    print("alt read NM:", alt.get_tag("NM"))
    # read sequence with site marked:
    seq = alt.query_sequence
    qlist = alt.query_qualities.tolist()
    site_idx = SITE0 - alt.reference_start
    print("read len:", len(seq), "site idx:", site_idx)
    # count the T-homopolymer containing the site
    lo = site_idx
    while lo - 1 >= 0 and seq[lo - 1] == "T":
        lo -= 1
    hi = site_idx
    while hi + 1 < len(seq) and seq[hi + 1] == "T":
        hi += 1
    print(f"T-homopolymer in alt read: idx {lo}..{hi} (len {hi-lo+1}), covers ref {alt.reference_start+lo+1}..{alt.reference_start+hi+1}")
    print("read qualities as chars:", "".join(chr(33 + q) for q in qlist))

# 3) corrected low-frequency noise: at each position, non-consensus bases
print("\nnon-consensus (noise) counts, window 19289700-19289730, tumor:")
for p in range(19289700, 19289731):
    if p not in consensus:
        continue
    cbase = consensus[p][0]
    noise = {b: n for b, (n, q) in counts[p].items() if b != cbase}
    if noise:
        print(f"  ref{p}: consensus {cbase} noise {noise}")