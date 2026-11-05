#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0250 (chr14:22192342 A>C).

Extra features added on top of the shared extractor:
  * NM / BQ / MQ baseline on REF reads (vs alt reads) so alt NM=2 can be judged
    against the local background instead of in isolation.
  * Exact mismatch positions of each alt read within +/-10bp of the locus
    (stereotyped mismatch offsets across alt reads = misalignment signature).
  * Per-alt-read local sequence context (query bases +/-5 around the alt base),
    CIGAR tuples, mate info, read length, and alt-base read position (5'/3' end).
  * Indel / other-mismatch burden in a +/-10bp window on ALT vs REF reads near
    the locus (indel-adjacent artifacts).
  * Normal sample: any low-BQ 'C' reads / all base counts (to catch hidden alt
    evidence below the primary filter) at this position.
  * Distinct start AND distinct mate positions among alt reads (fragment-level
    independence).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

FLANK = 10


def cig(aln):
    if aln.cigartuples is None:
        return None
    return [[op, ln] for op, ln in aln.cigartuples]


def mismatches_near(aln, chrom, pos0, window=FLANK):
    """Return list of (ref_pos, query_base, ref_base_from_read, ref_base_from_seq)
    within window of pos0 for aligned, non-match positions."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return out
    for qpos, rpos, rb in pairs:
        if rpos is None or qpos is None:
            continue
        if abs(rpos - pos0) > window:
            continue
        qb = aln.query_sequence[qpos].upper()
        if rb is not None:
            rbu = rb.upper()
            if qb != rbu:
                out.append([rpos, qb, rbu])
        else:
            out.append([rpos, qb, None])
    return out


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            r = dict(base=None, bq=None, mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                     qpos=qpos, qlen=qlen, ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                     nm=None, softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                     is_dup=bool(aln.is_duplicate), is_sec_supp=bool(aln.is_secondary or aln.is_supplementary),
                     proper_pair=bool(aln.is_proper_pair), cigar=cig(aln),
                     mate_start=(aln.next_reference_start if aln.next_reference_start is not None else None),
                     mate_rev=bool(aln.mate_is_reverse) if aln.mate_is_reverse is not None else None,
                     insert=(aln.template_length if aln.template_length is not None else None))
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            reads.append(r)

    def prim(r):
        return not (r["is_sec_supp"] or r["is_dup"])
    prim_r = [r for r in reads if prim(r)]
    ref_r = [r for r in prim_r if r["base"] == ref]
    alt_r = [r for r in prim_r if r["base"] == alt]
    oth_r = [r for r in prim_r if r["base"] not in (ref, alt)]

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                    min=float(min(v)), max=float(max(v)))

    def base_counts(rs):
        from collections import Counter
        return dict(Counter([r["base"] for r in rs if r["base"]]))

    out = dict(total=len(reads), primary=sorted(base_counts(prim_r)),
               ref_count=len(ref_r), alt_count=len(alt_r),
               other_bases=sorted(base_counts(oth_r)),
               vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4))
    out["ref_nm"] = agg([r["nm"] for r in ref_r])
    out["ref_mapq"] = agg([r["mapq"] for r in ref_r])
    out["ref_bq"] = agg([r["bq"] for r in ref_r])
    out["alt_nm"] = agg([r["nm"] for r in alt_r])
    out["alt_mapq"] = agg([r["mapq"] for r in alt_r])
    out["alt_bq"] = agg([r["bq"] for r in alt_r])
    out["alt_strand"] = dict(fwd=sum(1 for r in alt_r if not r["is_rev"]),
                             rev=sum(1 for r in alt_r if r["is_rev"]))
    out["ref_strand"] = dict(fwd=sum(1 for r in ref_r if not r["is_rev"]),
                             rev=sum(1 for r in ref_r if r["is_rev"]))
    out["alt_distinct_starts"] = len({r["ref_start"] for r in alt_r})
    out["alt_distinct_mate_starts"] = len({r["mate_start"] for r in alt_r})
    out["alt_end_dist"] = agg([min(r["qpos"], r["qlen"] - 1 - r["qpos"]) for r in alt_r
                               if r["qpos"] is not None and r["qlen"]])

    # per-alt-read deep dive
    table = []
    for r in alt_r:
        aln = None
        # reopen via pileup objects is gone; re-scan via fetch for matching read
        table.append(dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                          qpos=r["qpos"], qlen=r["qlen"], start=r["ref_start"], end=r["ref_end"],
                          nm=r["nm"], cigar="".join(f"{l}{'MIDNSHP=X'[o]}" for o, l in (r["cigar"] or [])),
                          mate_start=r["mate_start"], tlen=r["insert"]))
    out["alt_read_table2"] = table

    # mismatch context: fetch the reads again via fetch() to get aligned pairs
    deep = []
    for a_ in bam.fetch(chrom, pos0 - FLANK, pos0 + FLANK + 1):
        if not (a_.mapping_quality >= 0):
            continue
        if a_.is_secondary or a_.is_supplementary or a_.is_duplicate:
            continue
        if a_.reference_start is None:
            continue
        # only reads overlapping pos0 fully
        if not (a_.reference_start <= pos0 < (a_.reference_end or 0)):
            continue
        qpos0 = a_.get_aligned_pairs(with_seq=False)
        qp = None
        for q, rr in qpos0:
            if rr == pos0 and q is not None:
                qp = q
                break
        if qp is None:
            continue
        base = a_.query_sequence[qp].upper() if a_.query_sequence else None
        mm = mismatches_near(a_, chrom, pos0)
        indels = []
        for op, ln in (a_.cigartuples or []):
            if op in (1, 2):
                indels.append([op, ln])
        # mismatches within window EXCLUDING the variant position itself
        mm_no_var = [[rp, qb, rbb] for rp, qb, rbb in mm if rp != pos0]
        deep.append(dict(base=base, is_rev=bool(a_.is_reverse), start=int(a_.reference_start),
                         end=int(a_.reference_end or 0), nm=(int(a_.get_tag("NM")) if a_.has_tag("NM") else None),
                         mism_near=mm_no_var, indels_near=indels,
                         cigar="".join(f"{l}{'MIDNSHP=X'[o]}" for o, l in (a_.cigartuples or []))))
    alt_d = [d for d in deep if d["base"] == alt]
    ref_d = [d for d in deep if d["base"] == ref]
    out["deep_alt"] = alt_d
    out["mean_mism_near_alt"] = agg([len(d["mism_near"]) for d in alt_d]) if alt_d else dict(n=0)
    out["mean_mism_near_ref"] = agg([len(d["mism_near"]) for d in ref_d]) if ref_d else dict(n=0)
    out["alt_reads_with_nm_ge_3"] = sum(1 for d in alt_d if (d["nm"] or 0) >= 3)
    out["mm_offset_pattern_alt"] = sorted(
        Counter_ := __import__("collections").Counter(
            tuple(sorted((rp - pos0) for rp, *_ in d["mism_near"])) for d in alt_d).items())
    out["mm_offset_pattern_ref_top"] = sorted(
        __import__("collections").Counter(
            tuple(sorted((rp - pos0) for rp, *_ in d["mism_near"])) for d in ref_d).items())[:10]
    out["indel_reads_alt"] = sum(1 for d in alt_d if d["indels_near"])
    out["indel_reads_ref"] = sum(1 for d in ref_d if d["indels_near"])
    if alt_d:
        out["alt_ctx"] = [ (d["mism_near"]) for d in alt_d ]
    # low-BQ alt evidence check (all C bases regardless of BQ)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report["tumor"].items() if k not in ("deep_alt",)}, indent=2))
    print("--- NORMAL ---")
    print(json.dumps({k: v for k, v in report["normal"].items() if k not in ("deep_alt",)}, indent=2))
    print("--- TUMOR deep_alt mismatches ---")
    for d in report["tumor"]["deep_alt"]:
        print(d["base"], ("-" if d["is_rev"] else "+"),
              "start", d["start"], "nm", d["nm"], "mism", d["mism_near"], "indels", d["indels_near"])


if __name__ == "__main__":
    main()