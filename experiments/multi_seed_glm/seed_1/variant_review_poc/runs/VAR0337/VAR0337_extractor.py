#!/usr/bin/env python
"""Custom context extractor for VAR0337 chr10:66126573 A>C.

Copied from scripts/extract_pileup_features.py and modified to add:
  1. true distinct-fragment count (by read QNAME incl. mate overlap check) for alt reads
  2. neighborhood mismatch profile at pos-10..pos+10 (excluding locus): per-position
     counts of C-supporting reads and total mismatch burden in TUMOR, and same in NORMAL
  3. indel (I/D) events within pos-10..pos+10 in tumor and normal
  4. NM distribution of NORMAL ref reads (sanity that the normal reads match the
     local reference, i.e. ref=A is the true reference base)
  5. raw per-read table dump for the tumor alt reads (qname, mate info, cigar)
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 66126573, "A", "C"
POS0 = POS1 - 1
W = 10  # neighborhood half-width

outdir = os.path.dirname(os.path.abspath(__file__))


def collect(bam):
    """Collect per-read info at the locus and neighborhood mismatch/indel profile."""
    reads = []
    # locus reads
    col_iter = bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    for col in col_iter:
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            reads.append(dict(qname=aln.query_name, base=base, bq=bq,
                              mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                              end_dist=end_dist, nm=nm, is_dup=bool(aln.is_duplicate),
                              is_supp=bool(aln.is_supplementary), is_sec=bool(aln.is_secondary),
                              ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                              qstart=int(aln.query_alignment_start), qend=int(aln.query_alignment_end),
                              del_or_skip=(qpos is None),
                              cigar=aln.cigartuples))
    prim = [r for r in reads if not (r["is_dup"] or r["is_supp"] or r["is_sec"])]
    return reads, prim


def neighbor_profile(bam):
    """Per-position: number of reads carrying ALT (C) and total base-count, pos-10..pos+10."""
    lo, hi = POS0 - W, POS0 + W + 1
    prof = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < lo or p >= hi:
            continue
        cnt = {"A": 0, "C": 0, "G": 0, "T": 0, "other": 0, "del": 0, "ins": 0, "n": 0}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            cnt["n"] += 1
            if qpos is None:
                cnt["del"] += 1
                continue
            # insertion right after this base?
            if pr.indel is not None and pr.indel > 0:
                cnt["ins"] += 1
            if aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
                if b in "ACGT":
                    cnt[b] += 1
                else:
                    cnt["other"] += 1
        prof[str(p + 1)] = cnt
    return prof


def nm_all_normal_ref(bam):
    """NM distribution across all primary normal reads overlapping the locus."""
    vals = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            try:
                vals.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
    return vals


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    tr, tp = collect(bt)
    nr, np_ = collect(bn)
    tprof = neighbor_profile(bt)
    nprof = neighbor_profile(bn)
    n_nm = nm_all_normal_ref(bn)

    prim_alt = [r for r in tp if r["base"] == ALT and not r["del_or_skip"]]
    qnames = sorted({r["qname"] for r in prim_alt})
    # mate-overlap check: fragments where both mates carry ALT in the covered span
    per_frag = {}
    for r in prim_alt:
        per_frag.setdefault(r["qname"], []).append(r)

    # full per-read dump
    table = [dict(q=r["qname"], base=r["base"], bq=r["bq"], mapq=r["mapq"],
                  strand=("-" if r["is_rev"] else "+"), end=r["end_dist"], nm=r["nm"],
                  start=r["ref_start"], qstart=r["qstart"], qend=r["qend"],
                  cigar=r["cigar"]) for r in prim_alt]

    tumor_locus = dict(depth=len(tp),
                       ref=sum(1 for r in tp if r["base"] == REF),
                       alt=sum(1 for r in tp if r["base"] == ALT),
                       other=sum(1 for r in tp if r["base"] not in (REF, ALT)),
                       del_skip=sum(1 for r in tp if r["del_or_skip"]))
    normal_locus = dict(depth=len(np_),
                        ref=sum(1 for r in np_ if r["base"] == REF),
                        alt=sum(1 for r in np_ if r["base"] == ALT),
                        other=sum(1 for r in np_ if r["base"] not in (REF, ALT)),
                        del_skip=sum(1 for r in np_ if r["del_or_skip"]))

    def nm_stats(vals):
        vals2 = sorted(v for v in vals if v is not None)
        return dict(n=len(vals2), mean=round(float(st.mean(vals2)), 3) if vals2 else None,
                    median=float(st.median(vals2)) if vals2 else None,
                    nonzero=sum(1 for v in vals2 if v > 0),
                    dist={str(v): vals2.count(v) for v in sorted(set(vals2))})

    report = dict(
        variant_id="VAR0337-custom", locus=f"{CHROM}:{POS1}",
        tumor_locus=tumor_locus, normal_locus=normal_locus,
        tumor_alt_reads=len(prim_alt), tumor_alt_distinct_fragments=len(qnames),
        tumor_alt_fragments_per_read=sorted((len(v) for v in per_frag.values()), reverse=True),
        normal_refread_nm=nm_stats(n_nm),
        tumor_neighborhood=tprof, normal_neighborhood=nprof,
        tumor_alt_read_table=table,
    )
    out = os.path.join(outdir, "custom_context.json")
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2)
    # console summary
    print("TUMOR locus:", tumor_locus, " alt frags:", len(qnames))
    print("NORMAL locus:", normal_locus)
    print("NORMAL ref-read NM dist:", nm_stats(n_nm))
    print("pos, ref-reads, altC, A, C, G, T, other, del, ins   (TUMOR):")
    for p in range(POS0 - W, POS0 + W + 1):
        c = tprof.get(str(p + 1), {})
        print(f"  {p+1}: n={c.get('n')} C={c.get('C')} A={c.get('A')} G={c.get('G')} T={c.get('T')} oth={c.get('other')} del={c.get('del')} ins={c.get('ins')}")
    print("pos, ref-reads, altC, A, C, G, T, other, del, ins   (NORMAL):")
    for p in range(POS0 - W, POS0 + W + 1):
        c = nprof.get(str(p + 1), {})
        print(f"  {p+1}: n={c.get('n')} C={c.get('C')} A={c.get('A')} G={c.get('G')} T={c.get('T')} oth={c.get('other')} del={c.get('del')} ins={c.get('ins')}")
    print("full table ->", out)


if __name__ == "__main__":
    main()