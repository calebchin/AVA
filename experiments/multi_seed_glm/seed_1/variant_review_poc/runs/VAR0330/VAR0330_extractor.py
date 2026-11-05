"""Custom context probe v2 for VAR0330 (chr12:80867136 G>C).

Addition over the shared extractor (which was run unmodified):
  * Per-position window scan +/-30bp: the matched-normal's majority base is used
    as the per-position reference base (both samples MQ60, same germline genome),
    then the TUMOR's agreement to that base is tabulated. Positions where the
    tumor departs from the normal consensus mark a somatic SNV or a regional
    misalignment cluster (paralog/repeat).
  * Alt-read secondary-mismatch check: among tumor reads carrying the C at the
    locus, how many carry a second putative-nonref base within +/-30bp.
v1 bugfix: v1 flagged 'anything not G' as nonref, which was meaningless.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402
from collections import Counter  # noqa: E402

CHROM, POS = "chr12", 80867136
W = 30
lo, hi = POS - W, POS + W


def bases(handle):
    counts = {p: Counter() for p in range(lo, hi + 1)}
    for read in handle.fetch(CHROM, lo - 1, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            p = rpos + 1
            if p in counts:
                counts[p][seq[qpos]] += 1
    return counts


n = bases(open_normal())
t = bases(open_tumor())

rows = []
for p in range(lo, hi + 1):
    nb = n[p]
    if sum(nb.values()) < 5:
        continue
    cons, cons_c = nb.most_common(1)[0]
    tot = sum(nb.values())
    if cons_c / tot < 0.9:
        continue  # normal itself ambiguous -> skip (could be another real germline heterozygote)
    tb = t[p]
    ttot = sum(tb.values())
    other = sum(c for b, c in tb.items() if b != cons)
    if ttot and other / ttot >= 0.15:
        rows.append({"pos": p, "consensus": cons, "normal": dict(nb), "depth_n": tot,
                     "tumor": dict(tb), "depth_t": ttot,
                     "tumor_other_frac": round(other / ttot, 3)})

# secondary mismatches among the 39 locus-alt reads
sec = 0
locus_alt_reads = []
for read in open_tumor().fetch(CHROM, POS - 1, POS):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    qbase = None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos + 1 == POS:
            qbase = read.query_sequence[qpos]
            break
    if qbase != "C":
        continue
    locus_alt_reads.append(read)
extra = 0
for read in locus_alt_reads:
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        p = rpos + 1
        if p == POS or p not in n:
            continue
        nb = n[p]
        tot = sum(nb.values())
        if tot >= 5 and nb.most_common(1)[0][1] / tot >= 0.9 and read.query_sequence[qpos] != nb.most_common(1)[0][0]:
            extra += 1
            break
out = {"deviating_positions": rows,
       "locus_alt_reads": len(locus_alt_reads),
       "locus_alt_reads_with_extra_mismatch_in_30bp": extra}
fp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "neighbor_context.json")
with open(fp, "w") as f:
    json.dump(out, f, indent=2)
print("written", fp)
print(json.dumps(out, indent=2))