#!/usr/bin/env python
"""Third-pass probes for VAR0124, tumor + matched normal.
 1. read classes at site: 'short' (aligned span <=60bp) vs 'long'
 2. read-derived consensus per position over +/-40bp, then per-read mismatch
    counts vs consensus, split by class and by distance from the query 5' end
 3. NORMAL: does it also carry 52bp short reverse reads, and what do they show
    at the variant position and at the offsets the tumor alt reads occupy?
"""
import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 73953148
POS0 = POS1 - 1
W = 40


def collect(bam):
    reads = []
    for a in bam.fetch(CHROM, POS0 - W, POS0 + W):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None or a.query_qualities is None:
            continue
        seq = a.query_sequence.upper()
        qual = a.query_qualities
        pairs = dict((r_pos, q_pos) for q_pos, r_pos in a.get_aligned_pairs(matches_only=True))
        if not pairs:
            continue
        reads.append(dict(
            qname=a.query_name, rev=a.is_reverse, mapq=int(a.mapping_quality),
            nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
            ref_start=int(a.reference_start), ref_end=int(a.reference_end),
            qlen=a.query_length or len(seq), seq=seq, qual=qual, pairs=pairs))
    return reads


def analyze(name, reads):
    span = lambda r: r["ref_end"] - r["ref_start"]
    short = [r for r in reads if span(r) <= 60]
    long = [r for r in reads if span(r) > 60]

    # read-derived consensus per position in window
    cons = {}
    for p in range(POS0 - W, POS0 + W):
        c = Counter()
        for r in reads:
            qp = r["pairs"].get(p)
            if qp is not None:
                c[r["seq"][qp]] += 1
        if c:
            cons[p] = c.most_common(1)[0][0]

    # variant-position detail by class
    var = {"t": "T", "a": "A", "short": [], "long": []}
    at_var_short_rev, at_var_short = Counter(), Counter()
    for r in short:
        qp = r["pairs"].get(POS0)
        if qp is not None:
            at_var_short[r["seq"][qp]] += 1
            if r["rev"]:
                at_var_short_rev[r["seq"][qp]] += 1

    # mismatch profile: for each read, mismatches vs consensus within its span,
    # classified by distance from query 5' end (qpos) in bands
    bands = defaultdict(lambda: defaultdict(Counter))  # class -> band -> Counter(refpos->n_mm)
    band_reads = defaultdict(lambda: defaultdict(list))
    for cls, rs in (("short", short), ("long", long)):
        for r in rs:
            for p, qp in r["pairs"].items():
                if p not in cons:
                    continue
                cb = cons[p]
                if r["seq"][qp] != cb:
                    bands[cls]["all"][p - POS0] += 1
                    bands[cls]["tail" if qp <= 25 else "internal"][p - POS0] += 1
    summ = dict(
        n_reads=len(reads), n_short=len(short), n_long=len(long),
        short_spans=sorted({span(r) for r in short}),
        short_strands=Counter("-" if r["rev"] else "+" for r in short),
        short_mapq=Counter(r["mapq"] for r in short),
        short_nm=[r["nm"] for r in short],
        long_nm_median=(sorted(r["nm"] for r in long if r["nm"] is not None)[len(long) // 2]
                        if len(long) else None),
        varpos_bases_short=dict(at_var_short),
        varpos_bases_short_rev=dict(at_var_short_rev),
        varpos_bases_long=Counter(),
        short_mm_all={str(k): v for k, v in sorted(bands["short"]["all"].items())},
        long_mm_all={str(k): v for k, v in sorted(bands["long"]["all"].items())},
        short_mm_tail={str(k): v for k, v in sorted(bands["short"]["tail"].items())},
        short_mm_internal={str(k): v for k, v in sorted(bands["short"]["internal"].items())},
        long_mm_tail={str(k): v for k, v in sorted(bands["long"]["tail"].items())},
        short_reads=[dict(qname=r["qname"], rev=r["rev"], mapq=r["mapq"], nm=r["nm"],
                          span=span(r), ref_start=r["ref_start"], ref_end=r["ref_end"],
                          base_at_var=r["seq"][r["pairs"][POS0]] if POS0 in r["pairs"] else None,
                          qpos_at_var=r["pairs"].get(POS0),
                          bq_at_var=int(r["qual"][r["pairs"][POS0]]) if POS0 in r["pairs"] else None)
                     for r in short],
    )
    for r in long:
        qp = r["pairs"].get(POS0)
        if qp is not None:
            summ["varpos_bases_long"][r["seq"][qp]] += 1
    summ["varpos_bases_long"] = dict(summ["varpos_bases_long"])
    return summ


out = {}
out["tumor"] = analyze("tumor", collect(bam_access.open_tumor()))
out["normal"] = analyze("normal", collect(bam_access.open_normal()))
print(json.dumps(out, indent=1))