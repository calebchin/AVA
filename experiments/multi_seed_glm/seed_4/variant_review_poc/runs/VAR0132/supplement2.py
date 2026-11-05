"""Supplement pass 2: reference context via pileup consensus + window error profile."""
import collections, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr15", 57397684
POS0 = POS1 - 1
W = 25  # window +/-25bp

def pileup_counts(bam, start0, end0):
    """reference_pos -> Counter(base) over primary, non-dup reads."""
    cols = {}
    for col in bam.pileup(CHROM, start0, end0, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            c[a.query_sequence[qp].upper()] += 1
        cols[col.reference_pos] = c
    return cols

res = {}
for label, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    cols = pileup_counts(bam, POS0 - W, POS0 + W + 1)
    # consensus context
    ctx = []
    for p in range(POS0 - W, POS0 + W + 1):
        c = cols.get(p, {})
        base = c.most_common(1)[0][0] if c else "N"
        ctx.append(base)
    ref_base = cols[POS0].most_common(1)[0][0]
    assert ref_base == "C", f"ref base at pos is {ref_base}"
    # error profile: minor alleles (below 10% of column) per position, focusing on C>T
    minor = []
    for p in range(POS0 - W, POS0 + W + 1):
        if p == POS0:
            continue
        c = cols.get(p, collections.Counter())
        tot = sum(c.values())
        if tot < 20:
            continue
        cons, cn = c.most_common(1)[0]
        for b, n in c.items():
            if b != cons and n / tot >= 0.05:
                minor.append((p + 1, cons, b, n, tot))
    # C>T direction check across window: at C positions, how often is T the minor allele?
    ct = collections.Counter()
    for p, cons, b, n, tot in minor:
        ct[f"{cons}>{b}"] += n
    res[label] = {
        "ref_at_pos": ref_base,
        "context_25bp_left": "".join(ctx[:W]),
        "context_25bp_right": "".join(ctx[W + 1:]),
        "minor_allele_events_ge5pct": minor,
        "minor_by_direction": dict(ct),
    }

for k, v in res.items():
    print("==", k)
    print(json.dumps(v, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0132/supplement2.json", "w") as f:
    json.dump(res, f, indent=2)