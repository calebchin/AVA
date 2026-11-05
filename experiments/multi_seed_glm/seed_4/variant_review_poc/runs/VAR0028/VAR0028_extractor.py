#!/usr/bin/env python
"""VAR0028-specific deeper read-level analysis (modified copy of shared extractor).

Changes vs the shared script (all additive):
  1. Also analyzes REF reads (NM baseline, BQ, MQ) so alt-read NM can be judged
     against the local background.
  2. Mate corroboration: for each alt read, looks up its mate and, if the mate
     spans the locus, records the mate's base there (an independent read of the
     same DNA molecule, opposite strand).
  3. Fractional position of the variant base within each read (0..1) to judge
     "near end" properly relative to read length.
  4. Nearby-indel context: counts reads at the locus whose CIGAR contains an
     insertion/deletion within 10bp of the site.
  5. Distinct QNAME families / distinct (start, mate_start) molecule keys.
No verdict is computed here; output feeds my manual adjudication.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def indel_near_site(aln, pos0, window=10):
    """Does the read's CIGAR place an I/D within `window` bp of pos0?"""
    if aln.cigartuples is None:
        return False
    refpos = aln.reference_start
    for op, l in aln.cigartuples:
        if op in (1, 2) and abs(refpos - pos0) <= window:
            return True
        if op in (0, 2, 3, 7, 8):
            refpos += l
    return False


def collect(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = frac = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
                frac = round(qpos / max(1, qlen - 1), 3)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(qname=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                             end_dist=end_dist, frac=frac, nm=nm, softclip=softclip_len(aln),
                             is_dup=bool(aln.is_duplicate), is_qcfail=bool(aln.is_qcfail),
                             is_supp=bool(aln.is_supplementary), is_sec=bool(aln.is_secondary),
                             ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                             mate_start=int(aln.next_reference_start or -1),
                             indel_near=indel_near_site(aln, pos0), qpos=qpos, qlen=qlen))
    prim = [r for r in rows if not (r["is_dup"] or r["is_qcfail"] or r["is_supp"] or r["is_sec"])]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    return rows, prim, ref_r, alt_r


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def mate_base(bam, chrom, pos0, alt_read):
    """Base shown by the mate of this read at the locus, if the mate spans it."""
    ms = alt_read["mate_start"]
    if ms <= 0 or not (ms <= pos0 < alt_read["mate_start"]):
        return None
    # cheap check: mate region overlaps locus?
    for r in bam.fetch(chrom, pos0, pos0 + 1):
        if (r.query_name == alt_read["qname"]
                and (r.next_reference_start or -1) == alt_read["ref_start"]
                and not (r.is_duplicate or r.is_secondary
                         or r.is_supplementary or r.is_qcfail)):
            for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0):
                if col.reference_pos != pos0:
                    continue
                for pr in col.pileups:
                    if pr.alignment.query_name == alt_read["qname"]:
                        qp = pr.query_position
                        if qp is None:
                            return "del"
                        return pr.alignment.query_sequence[qp].upper()
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", alt=a.alt.upper())
    for samp, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows, prim, ref_r, alt_r = collect(bam, a.chrom, a.pos, a.ref, a.alt)
        info = dict(
            depth=len(prim), ref=len(ref_r), alt=len(alt_r),
            ref_nm=agg([r["nm"] for r in ref_r]),
            ref_bq=agg([r["bq"] for r in ref_r]),
            ref_nm_eq1_frac=round(sum(1 for r in ref_r if r["nm"] == 1) / max(1, len(ref_r)), 3),
            readlen=agg([r["qlen"] for r in prim]),
            alt_frac_pos=agg([r["frac"] for r in alt_r]),
            alt_nm_excluding_variant=None,
            reads_with_indel_near_site=sum(1 for r in prim if r["indel_near"]),
            alt_reads_with_indel_near_site=sum(1 for r in alt_r if r["indel_near"]),
            alt_molecule_keys=len({(r["ref_start"], r["mate_start"] if r["mate_start"] > 0 else None,
                                    r["is_rev"]) for r in alt_r}),
            alt_table=[],
        )
        for r in alt_r:
            mb = mate_base(bam, a.chrom, pos0, r)
            info["alt_table"].append(dict(
                qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
                mq=r["mapq"], nm=r["nm"], end_dist=r["end_dist"], frac_pos=r["frac"],
                ref_start=r["ref_start"], mate_start=r["mate_start"],
                indel_near=r["indel_near"], mate_base=mb,
                qpos5p3=("5p" if (r["is_rev"] and r["end_dist"] == r["qlen"] - 1 - r["qpos"]) or
                         (not r["is_rev"] and r["end_dist"] == r["qpos"]) else "3p")))
        report[samp] = info
        bam.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()