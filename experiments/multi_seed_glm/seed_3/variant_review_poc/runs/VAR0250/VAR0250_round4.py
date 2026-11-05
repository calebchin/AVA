import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1
fh = open_tumor()
n = 0
bases = collections.Counter()
rows = []
for rd in fh.fetch(CHROM, p0, p0 + 1):
    n += 1
    pairs = rd.get_aligned_pairs(matches_only=True)
    hit = [q for q, r in pairs if r == p0]
    b = rd.query_sequence[hit[0]] if hit else "nopair"
    bq = rd.query_qualities[hit[0]] if hit else -1
    bases[b] += 1
    rows.append({"qname": rd.query_name, "flag": rd.flag, "mapq": rd.mapping_quality,
                 "start0": rd.reference_start, "end0": rd.reference_end,
                 "len": rd.query_length, "base": b, "bq": bq,
                 "qpos_at_locus": hit[0] if hit else None,
                 "mate_start1": rd.next_reference_start + 1})
print(json.dumps({"n_reads": n, "bases": bases, "rows": rows}, indent=1))