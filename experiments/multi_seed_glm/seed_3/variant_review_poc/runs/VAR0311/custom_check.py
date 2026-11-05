import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0311")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr7", 57956027
pos0 = POS - 1  # 0-based

def pileup(af):
    per = collections.defaultdict(lambda: collections.Counter())
    strand_alt = collections.defaultdict(lambda: collections.Counter())
    af.reset()
    cov = 0
    for rd in af.fetch(start=pos0, end=pos0 + 1):
        if rd.is_duplicate or rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
            continue
        seq = rd.query_sequence
        qua = rd.query_qualities
        qpos = rd.get_reference_positions(full_length=True)
        # find query index for POS
        i = None
        for qi, rp in enumerate(qpos):
            if rp == pos0:
                i = qi
                break
        if i is None or i >= len(seq):
            continue
        cov += 1
        base, bq = seq[i], qua[i]
        per[POS][base] += 1
        if base == "G":
            strand_alt["alt"][(True if rd.is_reverse else False, bq)] += 1
    return cov, per[POS], strand_alt

out = {}
for name, fopen in (("tumor", open_tumor), ("normal", open_normal)):
    with fopen() as af:
        cov, counts, salt = pileup(af)
    out[name] = {"cov": cov, "counts": dict(counts), "alt_detail": {str(k): v for k, v in salt.items()}}

# Flanking low-freq mismatch scan (tumor): count ref vs non-ref at +-15bp to gauge site-specific error environment
def flank_mismatches(af):
    res = collections.defaultdict(collections.Counter)
    ref_bases = None
    with fopen_ref() as rf:
        pass
    return

with open_tumor() as af:
    cov_t, c_t, s_t = pileup(af)
with open_normal() as af:
    cov_n, c_n, s_n = pileup(af)

print(json.dumps({"tumor": {"cov": cov_t, "counts": dict(c_t), "alt_detail": s_t},
                  "normal": {"cov": cov_n, "counts": dict(c_n), "alt_detail": s_n}}, default=str))