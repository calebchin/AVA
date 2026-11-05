import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr18", 54239110  # 0-based
WIN = 150

fh = open_tumor()
# Build pileup across window from decent reads
counts = collections.defaultdict(collections.Counter)
ctx_reads = []
for read in fh.fetch(CHROM, POS - WIN, POS + WIN):
    if read.mapping_quality < 20 or read.is_duplicate:
        continue
    seq, qual = read.query_sequence, read.query_qualities
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        counts[rp][seq[qp]] += 1
# Print any position (excluding the site itself) with >=2 non-consensus bases
site = POS
ref_ctx = "".join(counts[p].most_common(1)[0][0] for p in range(site-10, site+11) if p in counts)
print("consensus context site-10..site+10 (site in caps):",
      "".join(c if i != 10 else c.upper() for i, c in enumerate(ref_ctx)))
print("--- positions within +-150 with >=2 non-consensus, non-(the site):")
for p in sorted(counts):
    c = counts[p]
    if sum(c.values()) < 30: continue
    base, bcount = c.most_common(1)[0]
    noncon = sum(v for b, v in c.items() if b != base)
    if noncon >= 3 and p != site:
        print(f"  {CHROM}:{p+1} consensus={base} cov={sum(c.values())} nonconsensus={noncon} {dict(c)}")
print("--- site counts:", dict(counts[site]))
