"""Wide-window divergent-haplotype probe for VAR0019."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr22", 23941275
POS0 = POS - 1
W = 150

def run(bam, label):
    reads = [r for r in bam.fetch(CHROM, POS0 - W, POS0 + W + 1)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and r.query_sequence]
    # consensus from MQ>=55, NM0 reads
    cnt = collections.defaultdict(collections.Counter)
    for r in reads:
        if r.mapping_quality < 55 or dict(r.get_tags()).get("NM", 0) != 0:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is not None:
                cnt[rp][r.query_sequence[qp]] += 1
    cons = {rp: c.most_common(1)[0][0] for rp, c in cnt.items() if c.most_common(1)[0][1] >= 30}
    # profile every read with >=2 mismatches in window or low MQ
    print(f"=== {label}: reads with mismatches in {POS-W}-{POS+W} ===")
    hap = collections.defaultdict(list)
    for r in sorted(reads, key=lambda x: x.reference_start):
        mism = []
        for qp, rp in r.get_aligned_pairs():
            if rp is None or rp not in cons:
                continue
            if r.query_sequence[qp] != cons[rp]:
                mism.append(f"{rp+1}{r.query_sequence[qp]}")
        if r.mapping_quality < 30 or len(mism) >= 2:
            key = tuple(m for m in mism if int(m[:-1]) != POS)
            hap[key].append((r.query_name.split(':')[-1], r.mapping_quality, r.reference_start + 1))
    for k, v in sorted(hap.items(), key=lambda kv: -len(kv[1])):
        if len(v) >= 2:
            print(json.dumps({"shared_mismatch_haplotype": list(k), "n_reads": len(v),
                              "reads": [{"id": a, "mq": b, "start": c} for a, b, c in v[:12]]}))
    mq_hist = collections.Counter("MQ%d" % (r.mapping_quality // 10 * 10) for r in reads)
    print(f"{label} window MQ hist: {dict(sorted(mq_hist.items()))}, n_reads={len(reads)}")

for fn, lab in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    bam = fn()
    run(bam, lab)
    bam.close()