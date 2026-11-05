#!/usr/bin/env python
"""VAR0320 modified extractor (copy of shared extract_pileup_features.py).

Run from the shared scripts dir on sys.path (bam_access import preserved).
Changes vs the shared script (all in service of judging a 1-alt-read candidate):
  1. Background NM distribution for REF reads (is NM=4 on the alt read unusual?).
  2. Full mismatch profile of each ALT read: every aligned position where the read
     base != consensus ref base, with (refpos, refbase, readbase, BQ, dist-from-read-end),
     plus CIGAR, read length, exact qpos, orientation, read name, and QNAME's mate
     evidence at the locus (a real variant molecule's mate, if it covers the site,
     should carry the alt base too).
  3. Neighbor context: +/-100 bp window, consensus-ref minor-allele counts per position,
     to see whether this locus sits in a locally noisy stretch.
  4. Error-rate proxy at the exact position: BQ distribution of any non-consensus base.
Everything else (pileup stepping, filters) matches the shared script.
"""
import json, os, sys, statistics as st
from collections import Counter
import pysam  # noqa: F401

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 19289714, "C", "T"
POS0 = POS1 - 1
WINDOW = 100


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def site_reads(bam):
    """All reads covering the site (nofilter pileup, no BQ filter), with ref-base called
    against the site-local consensus (majority base among non-alt reads)."""
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                out.append(dict(read=aln, base=None, bq=None))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            out.append(dict(read=aln, base=base, bq=bq))
    return out


def mismatch_profile(aln, site_ref_base=None):
    """Full per-read mismatch profile from the MD tag: every aligned offset where the
    read base differs from the expected reference base, with read base, BQ, and offset."""
    md = None
    try:
        md = aln.get_tag("MD")
    except KeyError:
        pass
    exp = md_expected(md, aln)
    if exp is None:
        return [], None
    seq = aln.query_sequence
    quals = aln.query_qualities
    prof = []
    for off, refb in exp.items():
        rb = seq[off].upper()
        if rb != refb:
            bq = int(quals[off]) if quals is not None else None
            prof.append(dict(align_off=off, ref=refb, read=rb, bq=bq,
                             dist_from_read_end=min(off, len(seq) - 1 - off)))
    prof.sort(key=lambda d: d["align_off"])
    return prof, md


def md_expected(md, aln):
    """Walk MD string -> expected ref base per aligned read offset."""
    import re
    if md is None:
        return None
    exp = {}
    off = 0
    i = 0
    while i < len(md):
        m = re.match(r"\d+", md[i:])
        if m:
            off += int(m.group(0))
            i += len(m.group(0))
            continue
        ch = md[i]
        if ch == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            i = j
            continue
        exp[off] = ch.upper()
        off += 1
        i += 1
    return exp


def window_minor_alleles(bam):
    lo, hi = POS0 - WINDOW, POS0 + WINDOW + 1
    counts = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=200_000,
                          min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if rp == POS0:
            continue
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[pr.query_position].upper()] += 1
        if not c:
            continue
        cons, n = c.most_common(1)[0]
        tot = sum(c.values())
        minor = {b: k for b, k in c.items() if b != cons and k >= 2}
        if minor:
            counts[rp + 1] = dict(consensus=cons, depth=tot, minor=minor)
    return counts


def nm_hist(bam):
    hist = Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            try:
                hist[int(aln.get_tag("NM"))] += 1
            except KeyError:
                pass
    return dict(sorted(hist.items()))


def main():
    report = dict(variant_id="VAR0320", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = site_reads(bam)
        valid = [r for r in reads if r["base"]]
        cons = Counter(r["base"] for r in valid).most_common(1)[0][0]
        prim = [r for r in valid
                if not (r["read"].is_secondary or r["read"].is_supplementary
                        or r["read"].is_duplicate or r["read"].is_qcfail)]
        alt_rows, ref_nms, ref_lens = [], [], []
        mate_rows = []
        for r in prim:
            aln = r["read"]
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if r["base"] == ALT:
                qlen = aln.query_length or len(aln.query_sequence)
                qpos = aln.get_reference_positions().index(POS0) if POS0 in aln.get_reference_positions() else None
                prof, md = mismatch_profile(aln, cons)
                # mate: fetch by qname via the index
                mate_evidence = None
                mate = None
                try:
                    mate = bam.mate(aln)
                except Exception:
                    mate = None
                if mate is not None:
                    mpos = mate.get_reference_positions()
                    covers = POS0 in mpos if mpos else False
                    mb = mb_q = None
                    if covers:
                        q = mpos.index(POS0)
                        mb = mate.query_sequence[q].upper()
                        mb_q = int(mate.query_qualities[q]) if mate.query_qualities is not None else None
                    mate_evidence = dict(
                        covers_site=covers, mate_base=mb, mate_bq=mb_q,
                        mate_mismatch_site=(None if mb is None else (mb != cons)),
                        mate_mapq=int(mate.mapping_quality), mate_rev=bool(mate.is_reverse),
                        mate_start=int(mate.reference_start), mate_nm=(int(mate.get_tag("NM")) if mate.has_tag("NM") else None))
                else:
                    mate_evidence = dict(mate_not_found=True)
                alt_rows.append(dict(
                    qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                    mapq=int(aln.mapping_quality), site_bq=r["bq"], site_base=r["base"],
                    qpos=qpos, read_len=qlen, end_dist=min(qpos, qlen - 1 - qpos),
                    cigar=aln.cigarstring, nm=nm, md=md, softclip=softclip(aln),
                    is_dup=aln.is_duplicate, is_qcfail=aln.is_qcfail,
                    proper_pair=aln.is_proper_pair, start=int(aln.reference_start),
                    mismatches=prof, mate=mate_evidence))
            elif r["base"] == cons.upper():
                if nm is not None:
                    ref_nms.append(nm)
                ref_lens.append(aln.query_length or len(aln.query_sequence))
        # non-consensus bases at the site among ALL primary reads (error-rate proxy)
        others = dict(Counter(r["base"] for r in prim if r["base"] != cons.upper()))
        win = window_minor_alleles(bam)
        bam.close()
        report[tag] = dict(
            site_consensus=cons, primary_depth=len(prim),
            site_base_counts=dict(Counter(r["base"] for r in prim)),
            non_consensus_bases=others,
            ref_nm_histogram=dict(sorted(Counter(ref_nms).items())),
            ref_nm_mean=round(float(st.mean(ref_nms)), 3) if ref_nms else None,
            ref_nm_median=st.median(ref_nms) if ref_nms else None,
            ref_read_len_histogram=dict(sorted(Counter(ref_lens).items())),
            alt_reads=alt_rows,
            window_minor_allele_positions=len(win),
            window_minor_allele_detail=win)
    # normal gets its own NM histogram of all primary reads at site
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0320_extra.json")
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "window_minor_allele_detail"}
                      for k, v in report.items() if k in ("tumor", "normal")}, indent=2, default=str)[:8000])
    print(f"window minor-allele positions tumor={report['tumor']['window_minor_allele_positions']} "
          f"normal={report['normal']['window_minor_allele_positions']}")
    print(f"saved {out_path}")


if __name__ == "__main__":
    main()