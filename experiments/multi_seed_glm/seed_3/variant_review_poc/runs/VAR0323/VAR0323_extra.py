#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py (VAR0323 only) adding:
 - per-alt-read full mismatch map (positions where base != column consensus) over a +/-60bp window
 - NM baseline distribution of ref reads at the site
 - context consensus mismatches for the 'other base' read
 - whether alt reads share identical extra mismatch positions (shared haplotype/paralog hint)
Changes vs shared script: new script; uses bam_access directly; no file elsewhere touched.
"""
import os, sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 64774081, "A", "T"
POS0 = POS1 - 1
FLANK = 60


def load(bam):
    """Return per-column consensus and per-read dict {refpos: base} for primary reads."""
    col_counts = {}
    reads = {}
    for row in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = row.reference_pos
        for pr in row.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            name = (aln.query_name, int(aln.reference_start), bool(aln.is_reverse))
            r = reads.setdefault(name, dict(ref_start=int(aln.reference_start),
                                            is_rev=bool(aln.is_reverse),
                                            mapq=int(aln.mapping_quality),
                                            nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                            mates={} if False else None, b={}))
            b = aln.query_sequence[pr.query_position].upper()
            r["b"][p] = b
            col_counts.setdefault(p, {})
            col_counts[p][b] = col_counts[p].get(b, 0) + 1
    return col_counts, reads


bt = bam_access.open_tumor()
col_counts, reads = load(bt)
bt.close()

locus_bases = col_counts.get(POS0, {})
site_profile = {b: c for b, c in sorted(locus_bases.items())}
primary = [r for r in reads.values() if r["nm"] is not None or True]
# classify reads at the locus
at_site = [r for r in reads.values() if POS0 in r["b"]]
alt_reads = [r for r in at_site if r["b"][POS0] == ALT]
ref_reads = [r for r in at_site if r["b"][POS0] == REF]
other_site = [r for r in at_site if r["b"][POS0] not in (REF, ALT)]

# consensus per column (bases with strong support, >=80% of column and count>=15)
consensus = {}
for p, cc in col_counts.items():
    tot = sum(cc.values())
    top_b, top_c = max(cc.items(), key=lambda kv: kv[1])
    if tot >= 15 and top_c / tot >= 0.80:
        consensus[p] = top_b


def mismatch_map(r, consensus):
    out = []
    for p, b in sorted(r["b"].items()):
        c = consensus.get(p)
        if c is not None and b != c:
            out.append([p - POS0, b, c])
    return out


alt_mms = [mismatch_map(r, consensus) for r in alt_reads]
ref_nm = sorted(int(r["nm"]) for r in ref_reads if r["nm"] is not None)
out = dict(
    locus=f"{CHROM}:{POS1}", site_base_counts=site_profile,
    ref_nm_median=(st.median(ref_nm) if ref_nm else None),
    ref_nm_hist={str(v): ref_nm.count(v) for v in sorted(set(ref_nm))},
    other_read_site_base=[r["b"][POS0] for r in other_site],
    other_read_strand=[("-" if r["is_rev"] else "+") for r in other_site],
    other_read_mapq=[r["mapq"] for r in other_site],
    alt_reads=[
        dict(strand=("-" if r["is_rev"] else "+"), mapq=r["mapq"], nm=r["nm"],
             site_mm=[[p - POS0, b, c] for p, b, c in mm if p - POS0 == 0],
             other_mismatches=[[p - POS0, b, c] for p, b, c in mm if p - POS0 != 0])
        for r, mm in zip(alt_reads, alt_mms)
    ],
)
# do the alt reads share the same set of non-locus mismatches?
other_sets = [tuple(map(tuple, d["other_mismatches"])) for d in out["alt_reads"]]
out["alt_shared_mismatch_pattern"] = (len(set(other_sets)), other_sets)
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0323/extra_stats.json", "w") as fh:
    json.dump(out, fh, indent=1)