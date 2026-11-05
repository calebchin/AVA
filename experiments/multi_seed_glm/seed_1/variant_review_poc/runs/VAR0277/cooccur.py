#!/usr/bin/env python
"""Co-occurrence analysis: do reads with G at chr5:84428650 also carry the downstream
minority alleles at 84428696/84428761/84428774/84428815/84428825? Plus read-family checks."""
import collections, json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

LOCI = [84428650, 84428696, 84428761, 84428774, 84428815, 84428825]
SPAN_LO = 84428620
SPAN_HI = 84428830


def build_sample(bam):
    # collect per-read dictionary across the span: read_id -> {pos: base}
    reads = {}
    for col in bam.pileup("chr5", SPAN_LO - 1, SPAN_HI, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            r = reads.setdefault(a.query_name, dict(strand="-" if a.is_reverse else "+",
                                                    mapq=int(a.mapping_quality),
                                                    nm=None, start=int(a.reference_start),
                                                    qlen=a.query_length, bases={}))
            r["bases"][p] = a.query_sequence[qpos].upper()
    for r in reads.values():
        r["nm"] = sum(1 for p, b in r["bases"].items() if False)
    return reads


def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = build_sample(bam)
        bam.close()
        # read genotype at each locus (only reads covering it)
        tab = {}
        for p in LOCI:
            c = collections.Counter()
            for r in reads.values():
                b = r["bases"].get(p)
                if b:
                    c[b] += 1
            tab[p] = dict(c)
        # co-occurrence: among reads carrying G at 84428650, what do they carry at the others?
        g_reads = {rid: r for rid, r in reads.items() if r["bases"].get(84428650) == "G"}
        a_reads = {rid: r for rid, r in reads.items() if r["bases"].get(84428650) == "A"}
        def geno(reads_set, p):
            c = collections.Counter(r["bases"].get(p, "-") for r in reads_set.values())
            return dict(c)
        co = {p: {"altG_reads": geno(g_reads, p), "ref_reads": geno(a_reads, p)} for p in LOCI
              if p != 84428650}
        # alt-read haplotype strings across all loci
        haplos = collections.Counter()
        for r in g_reads.values():
            haplos["".join(r["bases"].get(p, "-") for p in LOCI)] += 1
        ref_haplos = collections.Counter()
        for r in a_reads.values():
            ref_haplos["".join(r["bases"].get(p, "-") for p in LOCI)] += 1
        # read-position distribution of G base within read, and G read MQ vs ref read MQ at matched end-dist
        g_posfrac = [(r["bases"][84428650] and round((84428650 - r["start"]) / max(1, r["qlen"]), 2)) for r in g_reads.values()]
        a_posfrac = sorted(round((84428650 - r["start"]) / max(1, r["qlen"]), 2) for r in a_reads.values())
        out[name] = dict(
            counts_tab=tab,
            n_reads_covering_84428650=len([r for r in reads.values() if 84428650 in r["bases"]]),
            co_occurrence=co,
            G_read_haplotypes=dict(haplos),
            A_read_haplotypes_top=dict(ref_haplos.most_common(8)),
            G_reads=[dict(rid=i, strand=r["strand"], mapq=r["mapq"], start=r["start"],
                          frac_along=round((84428650 - r["start"]) / max(1, r["qlen"]), 2)) for i, r in g_reads.items()],
            A_reads_frac_along_hist=str(collections.Counter(a_posfrac)),
        )
        print(f"== {name} ==")
        print(" per-locus base counts:", tab)
        print(" n reads covering locus:", out[name]["n_reads_covering_84428650"])
        print(" G-read genotypes at other loci:", co)
        print(" G haplotypes (pos order 84428650,696,761,774,815,825):", dict(haplos))
        print(" top A haplotypes:", dict(ref_haplos.most_common(8)))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0277/cooccurrence.json", "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()