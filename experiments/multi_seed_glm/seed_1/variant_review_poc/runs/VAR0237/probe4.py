#!/usr/bin/env python
"""Probe 4: haplotype cross-tab for VAR0237 chr20:29359345 G>T."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe4_out.json"

result = {}
for samp in ("tumor", "normal"):
    bam = bam_access.open_tumor() if samp == "tumor" else bam_access.open_normal()
    reads = []
    for a in bam.fetch(CHROM, POS0 - 100, POS0 + 10):
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        def base_at(rp):
            for qp, p in a.get_aligned_pairs(matches_only=True):
                if p == rp:
                    bq = a.query_qualities[qp] if a.query_qualities is not None else 0
                    return (a.query_sequence[qp].upper(), int(bq))
            return (None, None)
        b0, q0 = base_at(POS0)
        if b0 is None:
            continue
        b_82 = base_at(POS0 - 82)[0]
        b_65 = base_at(POS0 - 65)[0]
        b_59 = base_at(POS0 - 59)[0]
        b_35 = base_at(POS0 - 35)[0]
        b_1 = base_at(POS0 + 1)[0]
        reads.append(dict(b0=b0, q0=q0, hap82=b_82, hap65=b_65, hap59=b_59,
                          hap35=b_35, hap1=b_1, mapq=int(a.mapping_quality),
                          rev=a.is_reverse, start=int(a.reference_start)))
    bam.close()
    # consensus per offset among all reads aligned there (majority)
    cons = {}
    for off in ("hap82", "hap65", "hap59", "hap35", "hap1", "b0"):
        c = collections.Counter(r[off] for r in reads if r[off] is not None)
        cons[off] = c.most_common()
    # divergence classes
    def divergent(r):
        # reads carrying T@-82 (vs consensus) = divergent haplotype members
        return (r["hap82"] is not None and r["hap82"] != cons["hap82"][0][0])
    div = [r for r in reads if divergent(r)]
    con = [r for r in reads if r["hap82"] is not None and not divergent(r)]
    unaligned = [r for r in reads if r["hap82"] is None]
    tab = {}
    for tag, grp in (("divergent", div), ("consensus", con), ("no_-82_anchor", unaligned)):
        tab[tag] = dict(
            n=len(grp),
            b0_counts=dict(collections.Counter(r["b0"] for r in grp)),
            rev=sum(1 for r in grp if r["rev"]), fwd=sum(1 for r in grp if not r["rev"]),
            mapqs=sorted(r["mapq"] for r in grp),
            hap35=dict(collections.Counter(r["hap35"] for r in grp)),
            hap1=dict(collections.Counter(r["hap1"] for r in grp)),
            hap65=dict(collections.Counter(r["hap65"] for r in grp)),
            hap59=dict(collections.Counter(r["hap59"] for r in grp)),
        )
    # alt reads detail
    alt = [r for r in reads if r["b0"] == "T"]
    result[samp] = dict(consensus=cons, groups=tab,
                        alt_reads=[dict(mapq=r["mapq"], rev=r["rev"], start=r["start"],
                                        hap82=r["hap82"], hap65=r["hap65"], hap59=r["hap59"],
                                        hap35=r["hap35"], hap1=r["hap1"]) for r in alt])

with open(OUT, "w") as fh:
    json.dump(result, fh, indent=1)
print(json.dumps(result, indent=1))