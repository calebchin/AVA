import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 105325197, "A", "G"
p0 = POS - 1
out = {}

# Sequence context +-10bp from tumor reads (consensus per sample)
def context(sample, fh):
    from collections import Counter
    ctx = Counter()
    for r in fh.fetch(CHROM, POS-11, POS+10):
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        seq = r.query_sequence
        ap = r.get_reference_positions()
        try:
            i = ap.index(p0)
        except ValueError:
            continue
        lo, hi = max(0, i-10), min(len(seq), i+11)
        ctx[seq[lo:hi]] += 1
    return ctx.most_common(3)

out["tumor_context_top3"] = context("tumor", open_tumor())
out["normal_context_top3"] = context("normal", open_normal())

# Alt-supporting reads in tumor: check for other mismatches in a +-15bp window,
# and whether both mates of the same fragment support alt.
from collections import defaultdict
frags = defaultdict(list)
mm = []
fh = open_tumor()
for r in fh.fetch(CHROM, POS-16, POS+15):
    if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    if r.query_sequence is None: continue
    ap = r.get_reference_positions()
    if p0 not in ap: continue
    i = ap.index(p0)
    if r.query_sequence[i] == ALT and (r.query_qualities is None or r.query_qualities[i] > 15):
        frags[r.query_name].append((r.is_read1, r.is_reverse, r.reference_start))
        # count mismatches within +-15bp window
        nm_win = 0
        for qpos, refp in r.get_aligned_pairs(matches_only=True):
            if abs(refp - p0) <= 15 and refp != p0:
                base = r.query_sequence[qpos]
                # approximate: compare to normal consensus elsewhere is costly; count via MD-like heuristic skipped
                nm_win += 0
        mm.append(nm_win)

out["alt_frag_querynames"] = {k: v for k, v in frags.items() if len(v) > 0}
out["alt_fragments"] = len(frags)
out["fragments_with_both_mates_alt"] = sum(1 for v in frags.values() if len(v) >= 2)
print(json.dumps(out, indent=1))
