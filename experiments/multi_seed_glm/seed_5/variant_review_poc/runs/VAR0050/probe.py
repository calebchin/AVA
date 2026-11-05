import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from collections import Counter, defaultdict
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr16", 7587587  # 0-based genomic

def probe(label, fh):
    print("====", label, "====")
    reads = []
    seen = set()
    it = fh.fetch(CHROM, POS0 - 200, POS0 + 200)
    for r in it:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_end is None or r.reference_start is None:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        key = (r.query_name, r.reference_start, r.flag)
        if key in seen:
            continue
        seen.add(key)
        reads.append(r)
    print("primary reads spanning site (dedup):", len(reads))
    base_at = {}
    for r in reads:
        qpos = POS0 - r.reference_start + r.query_alignment_start
        if qpos is None or qpos >= len(r.query_sequence):
            continue
        base_at.setdefault(r.query_sequence[qpos], []).append(r)
    print("bases at site:", {b: len(v) for b, v in base_at.items()})
    for b, rs in base_at.items():
        if b != "T":
            continue
        for r in rs:
            qpos = POS0 - r.reference_start + r.query_alignment_start
            mism = []
            indels = []
            for q, refpos, refb in r.get_aligned_pairs(with_seq=True):
                if q is None and refpos is None:
                    continue
                if q is None:
                    indels.append(("D", refpos))
                elif refpos is None:
                    indels.append(("I", q))
                else:
                    rb = r.query_sequence[q]
                    if rb != refb.upper():
                        mism.append((refpos + 1, refb.upper() + ">" + rb, r.query_qualities[q]))
            print("ALT read", r.query_name, "strand", "+" if r.is_forward else "-",
                  "start", r.reference_start + 1, "mq", r.mapping_quality,
                  "qidx", qpos, "leftEnd", qpos - r.query_alignment_start,
                  "rightEnd", len(r.query_sequence) - qpos - 1,
                  "bq_site", r.query_qualities[qpos])
            print("   mismatches:", mism)
            print("   indels:", indels[:12])
    # context: all non-ref bases within +/- 15 bp
    ctx = defaultdict(Counter)
    for r in reads:
        for q, refpos, refb in r.get_aligned_pairs(with_seq=True):
            if q is None or refpos is None:
                continue
            if abs(refpos - POS0) <= 15 and r.query_sequence[q] != refb.upper():
                if r.query_qualities[q] >= 20:
                    ctx[refpos + 1][r.query_sequence[q]] += 1
    print("non-ref bases >=BQ20 within +-15bp:")
    for p in sorted(ctx):
        print("  ", p, dict(ctx[p]))
    print()

probe("TUMOR", open_tumor())
probe("NORMAL", open_normal())