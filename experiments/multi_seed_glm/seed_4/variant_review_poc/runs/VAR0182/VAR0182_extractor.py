import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr7", 137907092  # 1-based

def scan(handle, label):
    pile = collections.defaultdict(lambda: {"A":0,"C":0,"G":0,"T":0,"other":0})
    depth = collections.Counter()
    for pileupcol in handle.pileup(CHROM, POS-60, POS+60, truncate=False, stepper="nofilter",
                                    min_baseq=0, min_mq=0, ignore_overlaps=False):
        p = pileupcol.reference_pos + 1  # 1-based
        if not (POS-40 <= p <= POS+40):
            continue
        for pr in pileupcol.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            q = pr.alignment.query_sequence[pr.query_position]
            bqq = pr.alignment.query_qualities[pr.query_position]
            rec = pile[p]
            if q in "ACGT":
                rec[q] += 1
            else:
                rec["other"] += 1
            depth[p] += 1
    out = {}
    for p in range(POS-40, POS+41):
        c = pile.get(p, {"A":0,"C":0,"G":0,"T":0,"other":0})
        d = depth.get(p, 0)
        top = max("ACGT", key=lambda b: c[b])
        # non-dominant base counts = mismatch noise
        second = max((c[b] for b in "ACGT" if b != top), default=0)
        out[p] = {"depth": d, "counts": c, "second": second}
    return out

t = scan(open_tumor(), "tumor")
n = scan(open_normal(), "normal")

report = {}
for p in range(POS-40, POS+41):
    trec, nrec = t[p], n[p]
    if trec["second"] >= 3 or nrec["second"] >= 3:
        report[p] = {"tumor": trec, "normal": nrec}
print(json.dumps({"target": POS, "sites_with_noise": report}, indent=1))