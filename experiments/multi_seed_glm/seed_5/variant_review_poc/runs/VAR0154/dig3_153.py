import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr7"
SITE = 53260314
LO, HI = 53260304, 53260326  # 1-based window

def consensus(bam, positions):
    ref = {}
    for p in positions:
        cnt = collections.Counter()
        for read in bam.fetch(CHROM, p - 1, p):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
            if (p - 1) in pairs:
                cnt[read.query_sequence[pairs[p - 1]]] += 1
        ref[p] = cnt.most_common(1)[0][0] if cnt else "N"
    return ref

positions = list(range(LO, HI))
t, n = open_tumor(), open_normal()
ref = consensus(t, positions)
refn = consensus(n, positions)
assert ref == refn or all(ref[p] in "N" or ref[p] == refn[p] for p in positions), "consensus mismatch"
print("consensus ref:", "".join(ref[p] for p in positions), "start", LO)

def scan(bam, label):
    print("=====", label, "=====")
    site_reads = []
    for read in bam.fetch(CHROM, SITE - 1, SITE):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
        if (SITE - 1) not in pairs:
            continue
        site_reads.append((read, pairs))
    # reads carrying T at window positions
    for p in positions:
        sup = []
        for read, pairs in site_reads:
            if (p - 1) in pairs:
                q = pairs[p - 1]
                b = read.query_sequence[q]
                if b == "T" and ref[p] != "T":
                    sup.append(read)
        if sup:
            print(f"pos {p} (ref {ref[p]}): {len(sup)} T-supporting reads:",
                  [(r.query_name[-8:], r.is_read1, r.reference_start + 1, r.query_length) for r in sup])
    # also: for the site T reads, list their window mismatch bases with BQ
    print("-- mismatch detail for each T@site read --")
    for read, pairs in site_reads:
        if read.query_sequence[pairs[SITE - 1]] != "T":
            continue
        mm = []
        for p in positions:
            if (p - 1) in pairs:
                q = pairs[p - 1]
                b = read.query_sequence[q]
                if b != ref[p]:
                    mm.append(f"{p}{ref[p]}>{b}(q{read.query_qualities[q]})")
        print(read.query_name[-8:], "1" if read.is_read1 else "2", "start", read.reference_start + 1,
              "rlen", read.query_length, "mm:", mm)

scan(t, "TUMOR")