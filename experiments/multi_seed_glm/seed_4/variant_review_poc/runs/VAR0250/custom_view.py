#!/usr/bin/env python
"""Custom view for VAR0250 chr14:22192342 A>C (my modified extractor copy).

Adds over the shared script:
- NM distribution of the REF reads (context for the alt reads' NM=2)
- full per-read mismatch map vs the local-read consensus in a +/-60bp window,
  for alt reads and a summary over ref reads
- read span, query offset of the variant base, dupe/mate flags.
"""
import sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
pos0 = POS - 1
FLANK = 60
win = range(pos0 - FLANK, pos0 + FLANK + 1)


def collect(bam):
    reads = [r for r in bam.fetch(CHROM, pos0, pos0 + 1)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
    counts = {p: collections.Counter() for p in win}
    for r in reads:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is not None and rp in counts and r.query_sequence:
                counts[rp][r.query_sequence[qp].upper()] += 1
    cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if c}
    ref_nms = collections.Counter()
    table = []
    for r in reads:
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == pos0:
                qpos = qp
                break
        if qpos is None or not r.query_sequence:
            continue
        base = r.query_sequence[qpos].upper()
        bq = int(r.query_qualities[qpos]) if r.query_qualities else None
        qlen = r.infer_query_length()
        end_dist = min(qpos, qlen - 1 - qpos)
        try:
            nm = int(r.get_tag("NM"))
        except KeyError:
            nm = None
        mism = [[rp - pos0, r.query_sequence[qp].upper(), int(r.query_qualities[qp])]
                for qp, rp in r.get_aligned_pairs(matches_only=True)
                if rp in cons and rp != pos0 and r.query_sequence[qp].upper() != cons[rp]]
        rec = dict(base=base, bq=bq, mapq=int(r.mapping_quality),
                   strand="-" if r.is_reverse else "+", end_dist=end_dist,
                   nm=nm, qpos=qpos, qlen=qlen,
                   start=r.reference_start, end=r.reference_end,
                   dupe=r.is_duplicate, mism=mism)
        if base == REF:
            ref_nms[nm] += 1
            rec["mism"] = None
        table.append(rec)
    return dict(n=len(reads), cons_at_locus=cons.get(pos0),
                ref_nm=dict(ref_nms), reads=table)


nm_list = []
out = {}
for name, op in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = op()
    rep = collect(bam)
    bam.close()
    out[name] = rep
    nms = [nm for nm, c in rep["ref_nm"].items() for _ in range(c)]
    nms.sort()
    rep["ref_nm_median"] = nms[len(nms) // 2] if nms else None
    print("=====", name)
    print("cons_at_locus:", rep["cons_at_locus"], "n_reads:", rep["n"])
    print("ref_nm dist:", rep["ref_nm"], "median:", rep["ref_nm_median"])
    alts = [t for t in rep["reads"] if t["base"] != REF]
    refs = [t for t in rep["reads"] if t["base"] == REF]
    print("ALT reads (%d):" % len(alts))
    for t in alts:
        print(json.dumps(t))
    # ref-read mismatch summary: how many bases off consensus, and positions
    mm_pos = collections.Counter()
    per_read_ncount = []
    for t in refs:
        if t["mism"]:
            for p, b, q in t["mism"]:
                mm_pos[(p, b)] += 1
            per_read_ncount.append(len(t["mism"]))
    print("REF reads with 0 mismatches vs consensus: %d/%d"
          % (sum(1 for x in per_read_ncount if x == 0), len(per_read_ncount)))
    print("ref mismatch positions (rel off, base):n ->",
          dict(sorted(mm_pos.items())))

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0250/custom_view.json", "w"), indent=1)