#!/usr/bin/env python
"""VAR0031 custom context analysis. My own copy; reads only the two alignment
files via bam_access. Adds features the shared extractor does not compute:
 - local per-base mismatch/error profile +/-30bp around the locus (background error rate)
 - tumor alt-read fragment detail (read1/read2, insert size, mate start, cigar)
 - per-read NM of ALL primary reads at the site (background alignment quality)
 - window columns with non-consensus signal (neighboring miscall context)
"""
import json, os, sys, statistics as st
import pysam  # noqa: F401  (pysam is what bam_access returns)

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr2", 73231720, "C", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0031/context.json"
FLANK = 30


def site_profile(bam):
    prof = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        counts = {}
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
            tot += 1
        if tot < 5:
            continue
        cons = max(counts, key=lambda k: counts[k])
        nonc = tot - counts[cons]
        prof.append(dict(pos=p + 1, refbase=cons, n=tot, nonconsensus=nonc,
                         noncons_frac=round(nonc / tot, 3),
                         alt_count=counts.get(ALT, 0)))
    return prof


def fragment_detail(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(pr.alignment.query_qualities[qp]) if aln.query_qualities else None
            rec = dict(base=base, role="ref" if base == REF else ("ALT" if base == ALT else "other"),
                       bq=bq, mq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                       read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                       qname=aln.query_name,
                       ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                       insert=int(aln.template_length or 0),
                       mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                       nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                       cigar=aln.cigarstring)
            if base == ALT:
                mm = []
                seq = aln.query_sequence
                qual = aln.query_qualities
                for tp, qp2 in aln.get_aligned_pairs(matches_only=False):
                    if tp is None or qp2 is None:
                        continue
                    if abs(tp - POS0) <= 10 and qp2 < len(seq) and seq[qp2].upper() != REF:
                        if tp == POS0:
                            continue  # the variant call itself
                        mm.append((tp + 1, seq[qp2].upper(),
                                   int(qual[qp2]) if qual else None))
                rec["other_mismatches_within_10bp"] = mm
            out.append(rec)
    return out


def mate_support(bam, alt_reads):
    """For each ALT-supporting read, fetch its mate and report the mate's base at
    the locus if the mate overlaps it."""
    res = []
    for r in alt_reads:
        ms = r.get("mate_start")
        if ms is None:
            res.append(dict(qname=r["qname"], mate="unmapped"))
            continue
        found = []
        try:
            for aln in bam.fetch(CHROM, ms, ms + 2):
                if aln.query_name != r["qname"]:
                    continue
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                # base at POS0 if mate spans it
                base = bq = None
                for tp, qp2 in aln.get_aligned_pairs(matches_only=True):
                    if tp == POS0 and qp2 is not None and aln.query_sequence is not None:
                        base = aln.query_sequence[qp2].upper()
                        bq = int(aln.query_qualities[qp2]) if aln.query_qualities else None
                found.append(dict(ref_start=int(aln.reference_start),
                                  rev=bool(aln.is_reverse), base=base, bq=bq))
        except Exception as e:
            res.append(dict(qname=r["qname"], error=str(e)))
            continue
        overlaps = [f for f in found if f["base"] is not None]
        res.append(dict(qname=r["qname"], n_mate_records=len(found),
                        mate_overlaps_locus=len(overlaps) > 0,
                        mate_base_at_locus=overlaps[0]["base"] if overlaps else None,
                        mate_bq=overlaps[0]["bq"] if overlaps else None,
                        supports_alt=(any(f["base"] == ALT for f in overlaps)) if overlaps else None))
    return res


def main():
    report = dict(variant_id="VAR0031-extra", locus=f"{CHROM}:{POS1}")
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report["tumor_mismatch_profile"] = site_profile(bt)
    report["normal_mismatch_profile"] = site_profile(bn)
    report["tumor_read_detail"] = fragment_detail(bt)
    report["normal_read_detail"] = fragment_detail(bn)
    report["tumor_mate_support"] = mate_support(bt, [r for r in report["tumor_read_detail"] if r["role"] == "ALT"])
    bt.close(); bn.close()

    for k in ("tumor_mismatch_profile", "normal_mismatch_profile"):
        fr = [p["noncons_frac"] for p in report[k] if p["pos"] != POS1]
        report[k.replace("profile", "background")] = dict(
            n_cols=len(fr),
            mean_noncons_frac=round(st.mean(fr), 4) if fr else None,
            median_noncons_frac=round(st.median(fr), 4) if fr else None,
            max_noncons_frac=round(max(fr), 4) if fr else None,
            cols_noncons_gt_0=sum(1 for f in fr if f > 0),
            alt_count_at_locus=[p["alt_count"] for p in report[k] if p["pos"] == POS1])

    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)

    for tag in ("tumor", "normal"):
        print(f"{tag.upper()} background:", report[f"{tag}_mismatch_background"])
    print("TUMOR ALT reads:")
    for r in report["tumor_read_detail"]:
        if r["role"] == "ALT":
            print("  ", r)
    altq = [r["bq"] for r in report["tumor_read_detail"] if r["role"] == "ALT"]
    print("TUMOR alt count:", len(altq))
    print("TUMOR other-base reads:", [r for r in report["tumor_read_detail"] if r["role"] == "other"])
    print("NORMAL non-ref reads:", [r for r in report["normal_read_detail"] if r["role"] != "ref"])
    print("TUMOR window columns noncons>0 (excl locus):",
          [(p["pos"], p["refbase"], p["nonconsensus"], f"/{p['n']}") for p in report["tumor_mismatch_profile"]
           if p["nonconsensus"] > 0 and p["pos"] != POS1])
    print("NORMAL window columns noncons>0 (excl locus):",
          [(p["pos"], p["refbase"], p["nonconsensus"], f"/{p['n']}") for p in report["normal_mismatch_profile"]
           if p["nonconsensus"] > 0 and p["pos"] != POS1])
    print("TUMOR NM distribution at locus:",
          {nm: sum(1 for r in report["tumor_read_detail"] if r["nm"] == nm)
           for nm in sorted({r["nm"] for r in report["tumor_read_detail"]})})
    print("NORMAL NM distribution at locus:",
          {nm: sum(1 for r in report["normal_read_detail"] if r["nm"] == nm)
           for nm in sorted({r["nm"] for r in report["normal_read_detail"]})})
    print("TUMOR mate support:", report["tumor_mate_support"])


if __name__ == "__main__":
    main()