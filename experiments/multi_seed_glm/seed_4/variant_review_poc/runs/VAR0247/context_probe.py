import sys, json, collections
import pysam

# custom context probe written for this adjudication only
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, W = "chr14", 99883204, 40
pos0 = POS - 1
win0, win1 = pos0 - W, pos0 + W + 1

def probe(bam, name):
    # tally non-reference mismatches per window position across all reads
    per_pos = collections.defaultdict(collections.Counter)  # pos -> base -> count
    start_counts = collections.Counter()
    alt_read_info = []
    for col in bam.pileup(CHROM, win0, win1, truncate=False, stepper="nofilter",
                          min_base_quality=0, max_depth=10000):
        p1 = col.reference_pos + 1
        for pr in col.pileups:
            r = pr.alignment
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            if pr.query_position is None:
                continue
            q = r.query_sequence[pr.query_position]
            bq = r.query_qualities[pr.query_position]
            per_pos[p1][q] += 1
        # first fragment start tally
    # second pass to catch fragment starts
    for r in bam.fetch(CHROM, win0, win1):
        if not (r.is_secondary or r.is_supplementary):
            start_counts[(r.reference_start, r.is_reverse)] += 1
    # ref base consensus per position (majority)
    rows = []
    for p1 in range(POS - 15, POS + 16):
        c = per_pos.get(p1, {})
        tot = sum(c.values())
        top = c.most_common()
        rows.append((p1, tot, top[:4]))
    return rows

tum = probe(open_tumor(), "tumor")
nor = probe(open_normal(), "normal")

out = {"tumor_window": [{"pos": p, "depth": t, "top": [[b, n] for b, n in c]} for p, t, c in tum],
       "normal_window": [{"pos": p, "depth": t, "top": [[b, n] for b, n in c]} for p, t, c in nor]}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0247/context_probe.json", "w") as f:
    json.dump(out, f, indent=1)

# human-readable: flag any other position with minority base > 0
for name, rows in (("TUMOR", tum), ("NORMAL", nor)):
    print("==", name, "pos,depth,majority,minorities==")
    for p, t, c in rows:
        if not c:
            continue
        maj, mn = c[0]
        minor = {b: n for b, n in c[1:] if n > 0}
        if minor:
            print(p, t, maj, "minor:", minor)