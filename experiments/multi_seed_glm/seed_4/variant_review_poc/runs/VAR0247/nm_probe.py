import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

POS = 99883204
alt_reads, ref_reads = [], []
for col in open_tumor().pileup("chr14", POS - 1, POS, truncate=True, stepper="nofilter",
                               min_base_quality=0, max_depth=10000):
    for pr in col.pileups:
        r = pr.alignment
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if pr.query_position is None:
            continue
        b = r.query_sequence[pr.query_position]
        (alt_reads if b == "T" else ref_reads).append(r)

def nm(r):
    try:
        return r.get_tag("NM")
    except KeyError:
        return None

print("ALT reads:", len(alt_reads), " REF reads:", len(ref_reads))
for name, rs in (("ALT", alt_reads), ("REF", ref_reads)):
    nms = sorted(x for x in (nm(r) for r in rs) if x is not None)
    if nms:
        n = len(nms)
        print(name, "NM n=%d med=%.1f mean=%.2f min=%d max=%d" % (
            n, nms[n // 2], sum(nms) / n, nms[0], nms[-1]))

# local consensus sequence +-25 around site from tumor pileup (majority base)
per = collections.defaultdict(collections.Counter)
for col in open_tumor().pileup("chr14", POS - 26, POS + 25, truncate=False,
                               stepper="nofilter", min_base_quality=0, max_depth=10000):
    p1 = col.reference_pos + 1
    for pr in col.pileups:
        r = pr.alignment
        if r.is_secondary or r.is_supplementary or pr.query_position is None:
            continue
        per[p1][r.query_sequence[pr.query_position]] += 1
seq = "".join(collections.Counter.most_common(per[p1])[0][0] if per.get(p1) else "?"
              for p1 in range(POS - 25, POS + 26))
print("local consensus seq (pos-25..+25, site at index 25):", seq)
# homopolymer / repeat check
print("context around site:", seq[20:31])