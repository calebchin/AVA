#!/usr/bin/env python
"""VAR0079 custom extractor (copy of shared extract_pileup_features.py, extended).

Changes vs the shared script (all additive; original fields unchanged):
1. ref_read_table + ref NM profile: compare alt-read mismatch burden (NM) against
   the ref-read baseline at the same locus.
2. per-read local mismatch counts: mismatches within +/-30bp of the variant on each
   read (from MD tag), so a single damaged read end is distinguishable from whole-read
   misalignment.
3. read-end context: whether the alt base sits within 10bp of the read end jointly with
   low BQ (classic end-damage signature).
4. normal deep count of alt allele already provided; unchanged.
5. flanking-allele scan: other non-ref alleles at positions -5..+5 around the locus per
   sample (neighbor-misalignment context).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

WINDOW = 30

def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def md_mismatch_positions(aln):
    """Yield reference positions of mismatches from the MD tag (no indels)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return []
    # parse MD string like "50A10C70"
    ref_pos = aln.reference_start
    out = []
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        n = int(num) if num else 0
        num = ""
        if n:
            ref_pos += n
        if c.isalpha():
            out.append(ref_pos)
            ref_pos += 1
            # handle e.g. "AC" consecutive (rare)
            i += 1
            continue
        if c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            ref_pos += (j - i - 1)
            i = j
            continue
        i += 1
    return out

def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            mm = md_mismatch_positions(aln) if aln.reference_start is not None else []
            local_mm = sum(1 for p in mm if abs(p - pos0) <= WINDOW)
            near_mm = [p for p in mm if abs(p - pos0) <= 10]
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                             qlen=(aln.query_length or len(aln.query_sequence) if aln.query_sequence else None),
                             qpos=qpos, softclip=softclip_len(aln),
                             dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                             supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                             ref_start=int(aln.reference_start) if aln.reference_start is not None else None,
                             ref_end=int(aln.reference_end) if aln.reference_end is not None else None,
                             local_mm=local_mm, near10_mm=[p - pos0 for p in near_mm],
                             skip=(qpos is None),
                             mate_start=(aln.next_reference_start if aln.next_reference_start is not None else None)))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"]) and not r["skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth = [r for r in prim if r["base"] not in (ref, alt)]

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                    min=float(min(v)), max=float(max(v)))

    out = dict(
        depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth), total=len(rows),
        ref_nm=agg([r["nm"] for r in ref_r]),
        ref_nm_gt2=sum(1 for r in ref_r if (r["nm"] or 0) > 2),
        ref_local_mm=agg([r["local_mm"] for r in ref_r]),
        alt_nm=agg([r["nm"] for r in alt_r]),
        alt_local_mm=agg([r["local_mm"] for r in alt_r]),
        alt_read_detail=[
            dict(strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
                 qlen=r["qlen"], qpos=r["qpos"], nm=r["nm"], local_mm=r["local_mm"],
                 near10_mm=r["near10_mm"], ref_start=r["ref_start"], ref_end=r["ref_end"],
                 softclip=r["softclip"], mate_start=r["mate_start"])
            for r in alt_r],
        ref_read_sample=[
            dict(strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
                 nm=r["nm"], local_mm=r["local_mm"]) for r in ref_r[:10]],
        ref_local_mm_gt1=sum(1 for r in ref_r if r["local_mm"] > 1),
        alt_local_mm_gt1=sum(1 for r in alt_r if r["local_mm"] > 1),
        alt_bq_lt20_and_end10=[dict(end_dist=r["end_dist"], bq=r["bq"]) for r in alt_r
                                if (r["bq"] or 0) < 20 and (r["end_dist"] is not None and r["end_dist"] <= 10)],
    )
    # flanking scan: within ±5bp, count non-ref alleles among all primary reads
    flank = {}
    for d in (-5, -2, -1, 1, 2, 5):
        p = pos0 + d
        cnt = {}
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                q = pr.query_position
                if q is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[q].upper()
                cnt[b] = cnt.get(b, 0) + 1
        flank[d] = cnt
    out["flank_alleles"] = flank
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
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", custom="VAR0079 extended extractor")
    bt = bam_access.open_tumor()
    rep["tumor"] = profile(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper()); bt.close()
    bn = bam_access.open_normal()
    rep["normal"] = profile(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper()); bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps(rep["tumor"], indent=1)[:4000])
    print("---- normal ----")
    print(json.dumps(rep["normal"], indent=1)[:1500])

if __name__ == "__main__":
    main()