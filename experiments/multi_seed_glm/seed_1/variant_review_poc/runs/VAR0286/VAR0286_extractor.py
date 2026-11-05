#!/usr/bin/env python
"""VAR0286 custom read-level view (modified copy of extract_pileup_features.py).
Adds: per-read qname/mate flags, fragment-level support via qnames, NM comparison
alt vs ref reads, local mismatch context around the locus, and mate-alt check."""
import json, os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr12", 85701891, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0286/custom_features.json"

def summarize(tag, bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # local mismatch context: count mismatches within +-10bp of locus
            local_mm = 0
            refseq_local = []
            try:
                fp = aln.get_aligned_pairs(with_seq=True)
                for p in fp:
                    if p[0] is not None and p[1] is not None and p[2] is not None:
                        if abs(p[1] - POS0) <= 10 and p[0] != qpos:
                            if p[2].upper() != "N" and aln.query_sequence[p[0]].upper() != p[2].upper():
                                local_mm += 1
            except Exception:
                pass
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), qname=aln.query_name,
                             read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                             start=int(aln.reference_start), nm=nm, local_mm=local_mm,
                             dup=aln.is_duplicate, sec=aln.is_secondary,
                             supp=aln.is_supplementary, qpos=qpos,
                             mate_alt=None))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"])]
    alt_rows = [r for r in prim if r["base"] == ALT]
    ref_rows = [r for r in prim if r["base"] == REF]
    # fragment grouping by qname
    frags = {}
    for r in prim:
        frags.setdefault(r["qname"], []).append(r)
    multi_alt_frags = {q: v for q, v in frags.items()
                       if sum(1 for x in v if x["base"] == ALT) >= 1}
    # mate-alt: re-open fetch for mates of alt reads to see if mate carries ALT at same locus
    res = dict(tag=tag, depth=len(prim), alt_n=len(alt_rows), ref_n=len(ref_rows),
               alt_nm_median=(st.median([r["nm"] for r in alt_rows]) if alt_rows else None),
               ref_nm_median=(st.median([r["nm"] for r in ref_rows]) if ref_rows else None),
               ref_nm_max=(max([r["nm"] for r in ref_rows]) if ref_rows else None),
               alt_nm_list=[r["nm"] for r in alt_rows],
               alt_local_mm=[r["local_mm"] for r in alt_rows],
               ref_local_mm_median=(st.median([r["local_mm"] for r in ref_rows]) if ref_rows else None),
               alt_reads=[dict(qname=r["qname"], rev=r["rev"], r1=r["read1"], r2=r["read2"],
                               start=r["start"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                               qpos=r["qpos"], local_mm=r["local_mm"]) for r in alt_rows],
               n_qnames_with_alt=len(multi_alt_frags),
               alt_reads_per_qname=sorted((len([x for x in v if x["base"] == ALT])
                                           for q, v in frags.items() if any(x["base"] == ALT for x in v)),
                                          reverse=True))
    # check mates of alt-bearing reads
    mate_info = []
    for r in alt_rows:
        aln = None
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            break
        # fetch reads overlapping mates region: instead iterate mate position
        try:
            mate_ref = None
        except Exception:
            mate_ref = None
        mate_info.append(dict(qname=r["qname"]))
    # do proper mate check via full fetch over mate positions
    alts_by_qname = collections.defaultdict(list)
    for r in alt_rows:
        alts_by_qname[r["qname"]].append(r)
    mate_records = []
    seen = set()
    for q, lst in alts_by_qname.items():
        seen.add(q)
    # fetch across the locus region and get all reads (mates included)
    for aln in bam.fetch(CHROM, POS0 - 5, POS0 + 5):
        if aln.query_name in seen:
            qpos = aln.reference_start
            base = None
            # find query pos at POS0
            try:
                for p in aln.get_aligned_pairs():
                    if p[1] == POS0:
                        qpos = p[0]
                        break
            except Exception:
                qpos = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            else:
                base = "DEL/SKIP"
            mate_records.append(dict(qname=aln.query_name, rev=bool(aln.is_reverse),
                                     start=int(aln.reference_start), r1=bool(aln.is_read1),
                                     r2=bool(aln.is_read2), base=base,
                                     dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary)))
    res["all_reads_at_locus_by_qname"] = mate_records
    return res

bt = bam_access.open_tumor()
t = summarize("tumor", bt); bt.close()
bn = bam_access.open_normal()
n = summarize("normal", bn); bn.close()
out = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT, tumor=t, normal=n)
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))