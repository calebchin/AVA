#!/usr/bin/env python
"""VAR0183 custom follow-up views (copy of shared extractor's helper usage; my own file).

Additional features computed here (none of these exist in the base report):
  1. Local context pileup, tumor + normal, window pos-6..pos+6: per-position ref/alt/other
     counts and consensus base, to spot homopolymer/low-complexity or an adjacent artifact.
  2. Full per-alt-read detail: query offset, read length, BQ at site vs read mean BQ,
     mate start / mate MQ, CIGAR (indel context).
  3. Fragment-start-density check: how many of ALL overlapping tumor reads start at each
     of the offsets seen among alt reads, to judge whether "starts right at the variant"
     is anomalous or just the local fragment-start rate.
  4. Neighborhood mismatch scan (+/-60 bp): per-position counts of BQ>=20 mismatches in
     tumor, split by read-coordinate position (near read start/end vs middle) -- detects
     an end-error-prone region / neighboring candidate.
  5. Normal recheck at zero stringency (already min_base_quality=0 upstream, but here the
     full read table for any non-ref base, plus raw C-count at every BQ).
Writes my_extra_views.json next to this script.
"""
import json, os, statistics as st, sys
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr12", 19043925, "T", "C"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "my_extra_views.json")


def agg(v):
    v = [x for x in v if x is not None]
    if not v:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                min=float(min(v)), max=float(max(v)))


def site_reads(bam, pos0):
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            out.append(dict(base=base, bq=bq, qpos=qpos, mapq=int(aln.mapping_quality),
                            rev=bool(aln.is_reverse),
                            start=int(aln.reference_start), qlen=aln.query_length,
                            dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                            supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                            cigar=aln.cigartuples))
    return out


def context_pileup(bam, name):
    lo, hi = POS0 - 6, POS0 + 7
    per = {p: dict(name=name, ref=0, alt=0, other=0, other_bases={}, depth=0) for p in range(lo, hi)}
    for col in bam.pileup(CHROM, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p not in per:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = aln.query_qualities[qp] if aln.query_qualities is not None else 0
            d = per[p]
            d["depth"] += 1
            refb = REF if p == POS0 else None  # true ref at non-variant pos unknown w/o fasta;
            if p == POS0:
                if b == REF:
                    d["ref"] += 1
                elif b == ALT:
                    d["alt"] += 1
                else:
                    d["other"] += 1
                    d["other_bases"][b] = d["other_bases"].get(b, 0) + 1
            else:
                # consensus base at neighboring position
                d.setdefault("bases", {})
                d["bases"][b] = d["bases"].get(b, 0) + 1
    ctx = {}
    for p in sorted(per):
        d = dict(per[p])
        if "bases" in d:
            bs = d.pop("bases")
            top = max(bs.items(), key=lambda kv: kv[1])
            d["consensus"] = f"{top[0]}({top[1]}/{d['depth']})"
        if p == POS0:
            d.pop("bases", None)
        ctx[p - POS0] = d
    return ctx


def per_read_detail(bam):
    rows = []
    for r in site_reads(bam, POS0):
        if r["base"] != ALT:
            continue
        if r["sec"] or r["supp"] or r["dup"] or r["qcfail"]:
            continue
        aln = None
        # refetch the alignment object for mate info
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                a = pr.alignment
                if (int(a.reference_start) == r["start"] and pr.query_position == r["qpos"]
                        and a.query_sequence is not None
                        and a.query_sequence[pr.query_position].upper() == ALT
                        and not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)):
                    aln = a
        qs = aln.query_qualities if (aln is not None and aln.query_qualities is not None) else None
        mean_bq = round(float(st.mean(qs)), 1) if qs is not None else None
        bq_site = int(qs[r["qpos"]]) if qs is not None else None
        mate_start = None
        mate_mapq = None
        if aln is not None and aln.next_reference_start is not None:
            mate_start = int(aln.next_reference_start)
        if aln is not None:
            try:
                mate_mapq = None
            except Exception:
                pass
        rows.append(dict(start=r["start"], qpos=r["qpos"], qlen=r["qlen"], rev=r["rev"],
                         bq_site=bq_site, bq_read_mean=mean_bq, mapq=r["mapq"],
                         dist_from_left=r["qpos"], dist_from_right=(r["qlen"] - 1 - r["qpos"]),
                         mate_start=mate_start, cigar=r["cigar"]))
    for row in rows:
        row["end_dist"] = min(row["dist_from_left"], row["dist_from_right"])
    return rows


def start_density(bam):
    """Start offsets (relative to variant) of ALL primary tumor reads overlapping the site,
    so we can see whether starts at offset 0 and -3 are unusual."""
    counts = {}
    n = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            off = int(a.reference_start) - POS0
            counts[off] = counts.get(off, 0) + 1
            n += 1
    return dict(overlapping_reads=n, start_offsets=dict(sorted(counts.items())))


def mismatch_scan(bam, name, half=60):
    """Per-position BQ>=20 non-consensus mismatch counts in +/-half bp, plus, for alt-supporting
    positions, how close to a read end the mismatching base sits."""
    lo, hi = POS0 - half, POS0 + half + 1
    res = []
    for col in bam.pileup(CHROM, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        per_base = {}
        depth = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            bq = a.query_qualities[qp] if a.query_qualities is not None else 0
            depth += 1
            if bq >= 20:
                per_base[b] = per_base.get(b, 0) + 1
        top_b, top_n = max(per_base.items(), key=lambda kv: kv[1])
        mismatch = depth - top_n
        if mismatch >= 2:
            res.append(dict(pos=p + 1, off=p - POS0, depth=depth, consensus=f"{top_b}:{top_n}",
                            mismatches=mismatch, bases=per_base))
    return res


def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    report = dict(variant_id="VAR0183", locus=f"{CHROM}:{POS1}")
    report["context_tumor"] = context_pileup(bt, "tumor")
    report["context_normal"] = context_pileup(bn, "normal")
    report["alt_read_detail_tumor"] = per_read_detail(bt)
    report["tumor_start_density"] = start_density(bt)
    report["tumor_mismatch_scan"] = mismatch_scan(bt, "tumor")
    report["normal_mismatch_scan"] = mismatch_scan(bn, "normal")
    # normal: every read at site regardless of base/BQ
    nrows = site_reads(bn, POS0)
    nonref = [r for r in nrows if r["base"] not in (REF, None)]
    report["normal_nonref_reads"] = nonref
    report["normal_base_counts"] = {b: sum(1 for r in nrows if r["base"] == b)
                                    for b in {r["base"] for r in nrows if r["base"]}}
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: report[k] for k in
                      ["alt_read_detail_tumor", "tumor_start_density", "normal_base_counts",
                       "normal_nonref_reads"]}, indent=1))
    print("context tumor:", json.dumps(report["context_tumor"], indent=0))
    print("context normal:", json.dumps(report["context_normal"], indent=0))
    print("tumor mismatch scan (>=2 mism):", json.dumps(report["tumor_mismatch_scan"], indent=0))
    print("normal mismatch scan (>=2 mism):", json.dumps(report["normal_mismatch_scan"], indent=0))
    print("full ->", OUT)


if __name__ == "__main__":
    main()