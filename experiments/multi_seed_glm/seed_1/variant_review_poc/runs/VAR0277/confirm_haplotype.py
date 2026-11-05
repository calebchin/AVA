#!/usr/bin/env python
"""Confirmation: per-read NM vs covered divergent-haplotype sites; MQ/strand of the
divergent family at the downstream sites; consensus reference bases; decay profile."""
import collections, json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access, statistics as st

HAP_LOCI = [(84428650, "A", "G"), (84428696, "T", "C"), (84428761, "T", "A"),
            (84428774, "A", "T"), (84428815, "T", "A"), (84428825, "T", "A")]


def run(name, opener):
    bam = opener()
    reads = {}
    for col in bam.pileup("chr5", 84428640, 84428840, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            r = reads.setdefault(a.query_name, dict(strand="-" if a.is_reverse else "+",
                                                    mapq=int(a.mapping_quality),
                                                    nm=None, bases={}))
            r["bases"][col.reference_pos + 1] = a.query_sequence[qpos].upper()
    # NM tags
    for qn in list(reads):
        pass
    nm_by_id = {}
    lo, hi = 84428649, 84428651
    for a in bam.fetch("chr5", 84428640, 84428840):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        try:
            nm_by_id[a.query_name] = int(a.get_tag("NM"))
        except KeyError:
            nm_by_id[a.query_name] = None
    bam.close()
    # consensus at each hap locus
    cons = {}
    for p, rb, ab in HAP_LOCI:
        c = collections.Counter(r["bases"].get(p) for r in reads.values() if p in r["bases"])
        cons[p] = c
    # alt-read NM decomposition: NM_expected = 1 (the G itself) + covered divergent sites (pos>650)
    alt_reads = {i: r for i, r in reads.items() if r["bases"].get(84428650) == "G"}
    ref_reads = {i: r for i, r in reads.items() if r["bases"].get(84428650) == "A"}
    rows = []
    for i, r in alt_reads.items():
        covered_div = [p for p, rb, ab in HAP_LOCI if p > 84428650 and r["bases"].get(p) == ab]
        expected = 1 + len(covered_div)
        nm = nm_by_id.get(i)
        rows.append(dict(read_id=i, nm=nm, n_div_sites_covered=len(covered_div),
                         expected_nm=expected, mapq=r["mapq"], strand=r["strand"],
                         nm_minus_expected=None if nm is None else nm - expected))
    diffs = [d["nm_minus_expected"] for d in rows if d["nm_minus_expected"] is not None]
    # family stats at each divergent locus: alt-supporting reads' MQ/strand
    fam = {}
    for p, rb, ab in HAP_LOCI:
        sup = [{"mapq": r["mapq"], "strand": r["strand"]} for r in reads.values()
               if r["bases"].get(p) == ab]
        mqs = [s["mapq"] for s in sup] or []
        fam[p] = dict(n_sup=len(sup), consensus=collections.Counter(cons[p]),
                      supp_mapq_med=(st.median(mqs) if mqs else None),
                      supp_mapq_lt20=sum(1 for q in mqs if q < 20),
                      n_rev=sum(1 for s in sup if s["strand"] == "-"),
                      n_fwd=len(sup) - sum(1 for s in sup if s["strand"] == "-"))
    ref_mq = [r["mapq"] for r in ref_reads.values()]
    print(f"== {name} ==")
    for p, rb, ab in HAP_LOCI:
        f = fam[p]
        print(f" pos {p}: sup={f['n_sup']} refvshal={dict(f['consensus'])} supMQmed={f['supp_mapq_med']} suppMQ<20={f['supp_mapq_lt20']} fwd/rev={f['n_fwd']}/{f['n_rev']}")
    print(" alt-read NM - expected (1 + covered divergent sites):", collections.Counter(diffs))
    print(" ref-read MQ median:", st.median(ref_mq), " n_ref_reads_in_span:", len(ref_reads))


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    run(name, opener)