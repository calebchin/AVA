import sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr11"
LO, HI = 1690500, 1690600  # search window for indels and starts

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    h = opener()
    cigars = collections.Counter()
    indel_reads = []
    for r in h.fetch(CHROM, LO, HI):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        cigars[r.cigarstring] += 1
        ops = r.cigartuples or []
        if any(op in (1, 2) for _, op in ops):
            indel_reads.append((r.query_name, r.cigarstring, r.reference_start + 1, r.mapping_quality))
    print(f"=== {name} cigars in {CHROM}:{LO}-{HI} ===")
    for c, n in cigars.most_common(8):
        print(f"   {c}: {n}")
    print(f"  reads with I/D: {len(indel_reads)}")
    for t in indel_reads[:10]:
        print(f"    {t}")
    # read length distribution
    lens = collections.Counter()
    for r in h.fetch(CHROM, LO, HI):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        lens[r.query_alignment_end - r.query_alignment_start] += 1
    print("  aligned-len hist:", dict(sorted(lens.items())))
    h.close()