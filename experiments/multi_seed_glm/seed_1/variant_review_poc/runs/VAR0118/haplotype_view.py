#!/usr/bin/env python
"""VAR0118 view 3: check ref reads' bases at offsets -8 and -1 (the shared flanking mismatches),
   per strand and per MAPQ, in both samples, to see if the divergent haplotype is alt-read-only."""
import os, sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 77064413, "G", "A"
OFFSETS = [-12, -8, -1, 0, 1]
res = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # gather reads over small window; store per-read bases at offsets
    reads = {}
    lo, hi = POS1 - 15, POS1 + 15
    for col in bam.pileup(CHROM, lo - 1, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo - 1 <= p < hi):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            key = aln.query_name
            d = reads.setdefault(key, dict(strand="rev" if aln.is_reverse else "fwd",
                                           mapq=int(aln.mapping_quality), bases={}))
            d["bases"][p - POS1] = aln.query_sequence[qp].upper()
    # classify reads by haplotype at (-8, -1, 0)
    hap = collections.Counter()
    hap_rev = collections.Counter()
    hap_fwd = collections.Counter()
    base_at = collections.defaultdict(collections.Counter)  # offset -> base -> count
    for d in reads.values():
        b = d["bases"]
        h = (b.get(-8, "."), b.get(-1, "."), b.get(0, "."))
        hap[h] += 1
        hap_rev[h if d["strand"] == "rev" else None] if False else None
        (hap_rev if d["strand"] == "rev" else hap_fwd)[h] += 1
        for o in OFFSETS:
            base_at[o][b.get(o, ".")] += 1
    res[tag] = dict(
        n_reads=len(reads),
        haplotypes_all={str(k): v for k, v in sorted(hap.items(), key=lambda x: -x[1])},
        haplotypes_rev={str(k): v for k, v in sorted(hap_rev.items(), key=lambda x: -x[1])},
        haplotypes_fwd={str(k): v for k, v in sorted(hap_fwd.items(), key=lambda x: -x[1])},
        base_counts_by_offset={str(o): dict(base_at[o]) for o in OFFSETS},
    )
    bam.close()

print(json.dumps(res, indent=2))