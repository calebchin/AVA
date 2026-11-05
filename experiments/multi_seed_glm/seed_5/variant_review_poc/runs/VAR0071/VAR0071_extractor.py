#!/usr/bin/env python
"""VAR0071 modified extractor copy (derived from scripts/extract_pileup_features.py).

Adds, without changing the original features:
  A. ref-read end-distance distribution (baseline to compare alt end-clustering against)
  B. mate-read confirmation: for each ALT fragment, fetch its mate and check the mate's
     base at the locus (and mate overlap if mates overlap the position)
  C. local mismatch context: mismatch rate in +/-30bp windows around the locus among
     reads spanning it (misalignment/FFPE context), with strand-specific C>T vs G>A tally
  D. neighbor sites: alt allele counts at pos +/-1..3 (context contamination check)
  E. mate start positions (distinct molecules fully, via qname grouping)
Reads only alignments via bam_access. Output: <out> as JSON, appended to the base report.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access


def site_profile(bam, chrom, pos0):
    """All primary reads spanning pos0 with their base/bq/mapq/end_dist/nm/strand."""
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(qname=aln.query_name, base=aln.query_sequence[qpos].upper(),
                             bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                             mapq=int(aln.mapping_quality), is_rev=aln.is_reverse,
                             end_dist=min(qpos, qlen - 1 - qpos), nm=nm,
                             ref_start=int(aln.reference_start), mate_start=aln.next_reference_start,
                             read_len=qlen, aln=aln))
    return rows


def local_mismatch_profile(bam, chrom, pos0, ref_base, window=30):
    """Mismatch statistics among primary reads spanning the locus, in [pos0-window, pos0+window]."""
    lo, hi = pos0 - window, pos0 + window
    per_read_mis = []
    conv = {}
    pos_mm = [0] * (window * 2 + 1)
    n_reads = 0
    for aln in bam.fetch(chrom, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.reference_start > pos0 or (aln.reference_end or 0) <= pos0:
            continue
        seq = aln.query_sequence
        quals = aln.query_qualities
        pairs = aln.get_aligned_pairs(with_seq=True)
        mism = 0
        for p in pairs:
            if p[0] is None or p[1] is None:
                continue
            if lo <= p[1] <= hi:
                call = seq[p[0]].upper()
                refb = p[2].upper() if p[2] else "N"
                if refb == "N":
                    continue
                qi = p[0]
                bq = quals[qi] if quals is not None else 0
                if call != refb and bq >= 20:
                    mism += 1
                    rel = p[1] - pos0
                    pos_mm[rel + window] += 1
                    conv[f"{refb}>{call}"] = conv.get(f"{refb}>{call}", 0) + 1
        per_read_mis.append(mism)
        n_reads += 1
    per_read_mis_sorted = sorted(per_read_mis) or [0]
    # exclude the variant site itself, which we count separately
    profile = dict(reads_spanning_site=n_reads,
                   mism_in_window_mean=round(float(st.mean(per_read_mis)), 3) if per_read_mis else None,
                   mism_in_window_median=st.median(per_read_mis_sorted),
                   mism_in_window_max=max(per_read_mis_sorted) if per_read_mis else None,
                   reads_ge5_mismatches=sum(1 for m in per_read_mis if m >= 5),
                   conversions_bq20=conv,
                   mism_per_relpos=pos_mm,
                   window=window)
    return profile


def neighbor_counts(bam, chrom, pos0, radius=3):
    """Alt/ref counts at nearby positions (same primary read set convention)."""
    out = []
    for d in range(-radius, radius + 1):
        p = pos0 + d
        if d == 0:
            continue
        rows = site_profile(bam, chrom, p)
        cnts = {}
        for r in rows:
            cnts[r["base"]] = cnts.get(r["base"], 0) + 1
        out.append(dict(offset=d, pos=p, counts=cnts, depth=len(rows)))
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
    chrom, pos1 = a.chrom, a.pos
    pos0 = pos1 - 1
    ref, alt = a.ref.upper(), a.alt.upper()

    with open(a.out) as fh:
        report = json.load(fh)

    extra = dict(base_extracted_features=report)

    for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = site_profile(bam, chrom, pos0)
        ref_r = [r for r in rows if r["base"] == ref]
        alt_r = [r for r in rows if r["base"] == alt]
        d_end = sorted([r["end_dist"] for r in ref_r])
        # neighbor context and local mismatch profile (do these BEFORE mate fetches:
        # bam.mate() seeks the remote handle and can disturb later iterators)
        nb = neighbor_counts(bam, chrom, pos0)
        lmm = local_mismatch_profile(bam, chrom, pos0, ref)
        # mate confirmation for alt fragments
        mates = []
        for r in alt_r:
            mate = None
            base_here = bq_here = qpos = None
            try:
                cand = bam.mate(r["aln"])
            except (OSError, ValueError) as e:
                mates.append(dict(qname=r["qname"], error=str(e)[:80]))
                continue
            if cand is not None:
                for pair in cand.get_aligned_pairs(matches_only=True):
                    if pair[1] == pos0:
                        qpos = pair[0]
                        break
                if qpos is not None:
                    base_here = cand.query_sequence[qpos].upper()
                    bq_here = cand.query_qualities[qpos] if cand.query_qualities else None
                mates.append(dict(qname=r["qname"], strand=("+" if not cand.is_reverse else "-"),
                                  mate_overlaps_site=qpos is not None,
                                  mate_base_here=base_here,
                                  mate_bq_here=bq_here if bq_here is not None else None,
                                  mate_start=int(cand.reference_start)))
        # alt fragments fully: molecule-level (group by qname; mates at different starts still same molecule)
        frag_qnames = {}
        for r in alt_r:
            frag_qnames.setdefault(r["qname"], []).append(r)
        # read-end distance to nearest end for all reads (baseline)
        ed = [r["end_dist"] for r in rows]
        base = dict(
            n_rows=len(rows),
            ref_end_dist=dict(n=len(d_end), mean=round(float(st.mean(d_end)), 2) if d_end else None,
                              median=st.median(d_end) if d_end else None,
                              min_min=None, frac_le30=round(sum(1 for d in d_end if d <= 30) / len(d_end), 3) if d_end else None),
            alt_end_dists=[r["end_dist"] for r in alt_r],
            reads_within30bp_frac_all=round(sum(1 for d in ed if d <= 30) / len(ed), 3) if ed else None,
            alt_fragments=len(frag_qnames),
            alt_fragment_members={q: len(v) for q, v in frag_qnames.items()},
            mate_table=mates,
            mates_overlapping=len([m for m in mates if m["mate_overlaps_site"]]),
            mates_confirming_alt=len([m for m in mates if m["mate_base_here"] == alt]),
            mates_supporting_ref_or_other=len([m for m in mates if m["mate_base_here"] not in (None, alt)]),
            neighbors=nb,
            local_mismatch=lmm,
        )
        extra[sample + "_extra"] = base
        bam.close()

    out_path = a.out.replace(".json", "") + "_extra.json"
    with open(out_path, "w") as fh:
        json.dump(extra, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in extra.items() if k != "base_extracted_features"}, indent=2, default=str)[:4000])
    print("full extra record:", out_path)


if __name__ == "__main__":
    main()