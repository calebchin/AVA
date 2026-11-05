import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

POS = 140125683  # 1-based
REF, ALT = "C", "G"
CHROM = "chr7"
REGION = (CHROM, POS - 51, POS + 50)

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    print("=== %s ===" % name, flush=True)
    reads = []
    for r in fh.fetch(REGION[0], REGION[1], REGION[2]):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions()
        if not rp or rp[0] > POS - 1 or rp[-1] < POS - 1:
            continue
        try:
            qp = rp.index(POS - 1)
        except ValueError:
            continue
        reads.append((r, qp))
    alt_reads = [(r, qp) for r, qp in reads if r.query_sequence[qp] == ALT]
    print("coversite=%d refs=%d alts=%d" % (len(reads), len(reads) - len(alt_reads), len(alt_reads)), flush=True)
    for r, qp in alt_reads:
        # mismatch positions relative to alignment (bases differing from ref base at each covered ref pos)
        rp = r.get_reference_positions()
        mm = []
        for k in rp:
            idx = rp.index(k)
            b = r.query_sequence[idx]
            bq = int(r.query_qualities[idx])
            if (POS == k + 1):
                tag = "(THE)"
            elif bq >= 30:
                tag = "HIGH"
            else:
                tag = "low"
            if (POS == k + 1) or (tag == "HIGH"):
                mm.append("%s:%d:%s%s" % (b, k + 1, tag, "" if POS == k + 1 else "(vs C)"))
        print("  ALT start=%d end=%d strand=%s cig=%s bq=%d mapq=%d nm=%s mateTID=%s" % (
            r.reference_start + 1, r.reference_end, "+" if not r.is_reverse else "-",
            r.cigarstring, int(r.query_qualities[qp]), r.mapping_quality,
            r.get_tag("NM") if r.has_tag("NM") else -1,
            ("same" if r.next_reference_id == r.reference_id else "diff")), flush=True)
        print("    high-BQ bases of interest:", mm, flush=True)
    # context errors among ref reads within +/-20bp
    ctx = Counter()
    ctx_reads = Counter()
    for r, qp in reads:
        if r.query_sequence[qp] != REF:
            continue
        rp = r.get_reference_positions()
        lo = max(rp[0], POS - 21 - 1)
        hi = min(rp[-1], POS + 19 - 1)
        for k in range(lo, hi + 1):
            if k + 1 == POS:
                continue
            idx = rp.index(k)
            b = r.query_sequence[idx]
            bq = int(r.query_qualities[idx])
            if b not in (REF, ALT) and bq >= 30:
                ctx["%s@%d" % (b, k + 1)] += 1
                ctx_reads["%s@%d" % (b, k + 1)] = ctx_reads["%s@%d" % (b, k + 1)] + 0  # placeholder
    print("high-BQ non-ref bases in +-20bp among REF reads (count by base@pos):", ctx.most_common(8), flush=True)
    fh.close()
print("DONE", flush=True)