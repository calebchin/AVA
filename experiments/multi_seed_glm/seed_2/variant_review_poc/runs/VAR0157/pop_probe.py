# Population probe for VAR0157: read-length/MQ structure at site, and edge-mismatch
# behavior of the MQ40/short-read subpopulation in a wider window.
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr15", 50509429, "C", "G"

t = bam_access.open_tumor()
reads = [a for a in t.fetch(CHROM, POS0, POS0 + 1)
         if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)
         and a.query_sequence is not None]

lens = Counter()
mq_by_pop = Counter()
short_mq40 = []
for a in reads:
    qlen = a.query_length
    pop = "short<=100" if qlen <= 100 else "long"
    mq_band = "MQ40" if a.mapping_quality == 40 else ("MQ<40" if a.mapping_quality < 40 else "MQ>=48")
    lens[qlen] += 1
    mq_by_pop[(pop, mq_band)] += 1
    base = None
    qpos = None
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qpos, base = qp, a.query_sequence[qp].upper()
            break
    if base:
        end_dist = min(qpos, qlen - 1 - qpos)
        if pop == "short<=100" or mq_band in ("MQ40", "MQ<40"):
            short_mq40.append((a.query_name[:30], qlen, a.mapping_quality, a.is_reverse, base, end_dist))

print("read-length histogram:", dict(sorted(lens.items())))
print("pop x MQ:", dict(mq_by_pop))
print("\nshort-or-lowMQ reads at site (name, qlen, MQ, rev, base, end_dist):")
for row in sorted(short_mq40, key=lambda x: (x[3], x[5])):
    print("  ", row)

# edge-mismatch scan: among short/MQ40 reads spanning +/- window, do terminal bases show
# miscalls (C>G specifically) at elevated rates vs long MQ60 reads?
W = 60
edge_stats = {"short_mq40": Counter(), "long_mq60": Counter()}
for a in t.fetch(CHROM, POS0 - W, POS0 + W):
    if (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail
            or a.query_sequence is None):
        continue
    qlen = a.query_length
    pop = "short_mq40" if (qlen <= 100 or a.mapping_quality <= 40) else "long_mq60"
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if not (POS0 - 15 <= rp <= POS0 + 15):
            continue
        b = a.query_sequence[qp].upper()
        ed = min(qp, qlen - 1 - qp)
        band = "end8" if ed <= 8 else ("end30" if ed <= 30 else "mid")
        edge_stats[pop][f"{band}_{b}"] += 1
for pop, c in edge_stats.items():
    print(f"\n{pop}: base counts by end-distance band, +/-15bp window")
    for band in ("end8", "end30", "mid"):
        sub = {k.split("_")[1]: v for k, v in c.items() if k.startswith(band + "_")}
        tot = sum(sub.values())
        print(f"  {band}: tot={tot} {dict(sub.most_common())}")