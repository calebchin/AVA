import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr17"
zero = 72568376 - 1


def md_mismatch_map(r):
    if not r.has_tag("MD"):
        return {}
    md = r.get_tag("MD")
    pairs = r.get_aligned_pairs(with_seq=False)
    qpos_by_rpos = {rp: qp for qp, rp in pairs if rp is not None and qp is not None}
    seq = r.query_sequence
    res = {}
    p = r.reference_start
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        elif ch.isalpha():
            if num:
                p += int(num)
                num = ""
            qp = qpos_by_rpos.get(p)
            if qp is not None and seq is not None and qp < len(seq):
                res[p] = seq[qp]
            p += 1
        elif ch == "^":
            pass
    return res


for name, fh in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    # pileup over +/-60bp window using aligned pairs (correct mapping)
    agg = collections.defaultdict(collections.Counter)
    fwd = collections.defaultdict(collections.Counter)
    rev = collections.defaultdict(collections.Counter)
    for r in fh.fetch(CHROM, zero - 60, zero + 60):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        pairs = r.get_aligned_pairs(with_seq=False)
        tgt = None
        bucket = rev if r.is_reverse else fwd
        for qp, rp in pairs:
            if qp is None or rp is None:
                continue
            agg[rp][seq[qp]] += 1
            bucket[rp][seq[qp]] += 1
    print("=" * 12, name)
    lo, hi = zero - 12, zero + 2
    hdr = ["refpos", "depth"] + [f"{p+1}" for p in range(lo, hi + 1)]
    for p in range(lo, hi + 1):
        c = agg[p]; tot = sum(c.values())
        cf = fwd[p]; cr = rev[p]
        print(f"{p+1} fwd:" + " ".join(f"{b}{v}" for b, v in sorted(cf.items())) +
              f" | rev:" + " ".join(f"{b}{v}" for b, v in sorted(cr.items())) +
              f" | all: " + " ".join(f"{b}{v}" for b, v in sorted(c.items())))
    fh.close()