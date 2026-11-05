#!/usr/bin/env python
"""Supplemental read-level views for VAR0038 (private copy; not the shared script).

Read-driven, no external reference: REF reads within +/-60bp define the local
consensus; mismatches of ALT and REF reads are computed against that consensus.
Derives:
  1. NM histogram of REF reads vs ALT reads.
  2. Per-offset mismatch counts (+/-60bp) for ALT vs REF reads vs consensus.
  3. Reads per fragment start for ALT reads.
  4. Non-(G/A) bases at the locus.
Run with -I.
"""
import json, statistics as st
from collections import Counter
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 112935314, "G", "A"
POS0 = POS1 - 1
WIN = 60


def run(sample, opener):
    bam = opener()
    reads = list(bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))
    bucket = {"alt": [], "ref": []}
    locus_other = []
    for a in reads:
        if a.is_secondary or a.is_supplementary:
            continue
        qpos = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        b = a.query_sequence[qpos].upper()
        bq = a.query_qualities[qpos] if a.query_qualities else -1
        if b == ALT:
            bucket["alt"].append(a)
        elif b == REF and bq >= 20:
            bucket["ref"].append(a)
        else:
            locus_other.append(dict(base=b, bq=int(bq), mapq=int(a.mapping_quality),
                                    dup=bool(a.is_duplicate)))

    # consensus from REF reads, keyed by reference position
    per_pos = {}
    for a in bucket["ref"]:
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if POS0 - WIN <= rp <= POS0 + WIN:
                per_pos.setdefault(rp, Counter())[a.query_sequence[qp].upper()] += 1
    consensus = {rp: c.most_common(1)[0][0] for rp, c in per_pos.items()}

    def nm_hist(objs):
        vals = []
        for a in objs:
            try:
                vals.append(int(a.get_tag("NM")))
            except KeyError:
                pass
        return dict(n=len(vals), hist=dict(sorted(Counter(vals).items())),
                    median=(st.median(vals) if vals else None))

    def mismatch_offsets(objs):
        agg = Counter()
        n_mm = []
        multi = {}  # reads hitting >=2 offsets vs single
        for a in objs:
            seq = a.query_sequence
            mine = []
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                refb = consensus.get(rp)
                if refb is None:
                    continue
                if seq[qp].upper() != refb:
                    off = rp - POS0
                    agg[off] += 1
                    mine.append(off)
            n_mm.append(len(mine))
            if len(mine) > 1:
                multi[str(tuple(sorted(mine)))] = multi.get(str(tuple(sorted(mine))), 0) + 1
        return (dict(sorted(agg.items())),
                dict(n=len(n_mm), median=(st.median(n_mm) if n_mm else None),
                     zero=sum(1 for x in n_mm if x == 0)),
                dict(sorted(multi.items(), key=lambda kv: -kv[1])[:8]))

    mo_a, pr_a, ma = mismatch_offsets(bucket["alt"])
    mo_r, pr_r, mr = mismatch_offsets(bucket["ref"])

    res = dict(n_alt=len(bucket["alt"]), n_ref=len(bucket["ref"]),
               nm_alt=nm_hist(bucket["alt"]), nm_ref=nm_hist(bucket["ref"]),
               mismatch_offsets_alt=mo_a, per_read_local_mismatch_alt=pr_a,
               alt_multi_mismatch_reads=ma,
               mismatch_offsets_ref=mo_r, per_read_local_mismatch_ref=pr_r,
               ref_multi_mismatch_reads=mr,
               other_base_at_locus=locus_other,
               consensus_locus=consensus.get(POS0))
    if sample == "tumor":
        starts = Counter(a.reference_start for a in bucket["alt"])
        res["reads_per_fragment_start"] = dict(sorted(starts.items()))
    bam.close()
    return res


out = {"tumor": run("tumor", bam_access.open_tumor),
       "normal": run("normal", bam_access.open_normal)}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0038/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2)

for k in ("tumor", "normal"):
    v = out[k]
    print(f"== {k}: n_alt={v['n_alt']} n_ref={v['n_ref']} consensus_locus={v['consensus_locus']}")
    print("  NM alt:", v["nm_alt"], " NM ref:", v["nm_ref"])
    print("  offsets alt:", v["mismatch_offsets_alt"])
    print("  offsets ref:", v["mismatch_offsets_ref"])
    print("  per-read local MM alt:", v["per_read_local_mismatch_alt"], " ref:", v["per_read_local_mismatch_ref"])
    print("  alt multi-MM patterns:", v.get("alt_multi_mismatch_reads"))
    print("  ref multi-MM patterns:", v.get("ref_multi_mismatch_reads"))
    print("  other base at locus:", v["other_base_at_locus"])
    if k == "tumor":
        print("  reads per fragment start:", v["reads_per_fragment_start"])