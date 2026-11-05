#!/usr/bin/env python
"""Custom context analysis for VAR0262 (chr14:32742922 C>T).

Baseline features + error-context tests, derived from the alignment files only.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr14", 32742922
POS0 = POS1 - 1


def readinfo(aln, pos0):
    """Return per-read state at pos0 for reads overlapping a region."""
    for col in aln.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            al = pr.alignment
            qpos = pr.query_position
            out = dict(read_id=al.query_name, base=None, bq=None,
                       mapq=int(al.mapping_quality), rev=bool(al.is_reverse),
                       read1=al.is_read1, nm=None, ref_start=int(al.reference_start),
                       cigar=al.cigarstring)
            if qpos is not None and al.query_sequence is not None:
                out["base"] = al.query_sequence[qpos].upper()
                if al.query_qualities is not None:
                    out["bq"] = int(al.query_qualities[qpos])
                qlen = al.query_length or len(al.query_sequence)
                out["end_dist"] = min(qpos, qlen - 1 - qpos)
                out["qpos"] = qpos
                out["qlen"] = qlen
            try:
                out["nm"] = int(al.get_tag("NM"))
            except KeyError:
                pass
            out["primary"] = not (al.is_secondary or al.is_supplementary
                                  or al.is_duplicate or al.is_qcfail)
            yield out


def per_read_mismatch_profile(aln, span0, span1):
    """Per read over a window: count of mismatches vs reference C>T and other."""
    # use get_aligned_pairs on the fetched region
    res = []
    for al in aln.fetch(CHROM, span0, span1):
        if al.is_secondary or al.is_supplementary:
            continue
        seq = al.query_sequence
        quals = al.query_qualities
        if seq is None:
            continue
        refpos_map = {rp: q for q, rp in al.get_aligned_pairs(matches_only=True) if rp is not None}
        ct = []  # (pos, bq) where read has T but reference C
        other_mism = []
        for rp, q in refpos_map.items():
            if span0 <= rp <= span1:
                # reference base unknown from reads alone for non-target;
                # approximate: count bases identical to consensus? skip
                pass
        res.append(al)
    return res


def baseline(bam, alt_base="T"):
    ref_reads, alt_reads = [], []
    for r in readinfo(bam, POS0):
        if not r["primary"] or r["base"] is None:
            continue
        (alt_reads if r["base"] == alt_base else ref_reads).append(r)
    return ref_reads, alt_reads


def summarize(reads, keyfn):
    vals = [keyfn(r) for r in reads if keyfn(r) is not None]
    if not vals:
        return None
    return dict(n=len(vals), mean=round(st.mean(vals), 3), median=st.median(vals),
                min=min(vals), max=max(vals))


def main():
    out = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        ref_r, alt_r = baseline(bam)
        info = {}
        info["ref_read_len"] = summarize(ref_r, lambda r: r["qlen"])
        info["ref_nm"] = summarize(ref_r, lambda r: r["nm"])
        info["ref_end_dist"] = summarize(ref_r, lambda r: r["end_dist"])
        info["alt_read_len"] = summarize(alt_r, lambda r: r["qlen"])
        info["alt_nm"] = summarize(alt_r, lambda r: r["nm"])
        info["ref_read1_frac"] = round(sum(r["read1"] for r in ref_r) / len(ref_r), 3) if ref_r else None
        info["alt_read1"] = sum(r["read1"] for r in alt_r)
        # qpos distribution (where in the read the alt base falls, from left)
        info["alt_qpos"] = sorted(r["qpos"] for r in alt_r if r.get("qpos") is not None)
        info["alt_cigars"] = Counter(r["cigar"] for r in alt_r)
        info["ref_fwd"] = sum(not r["rev"] for r in ref_r)
        info["ref_rev"] = sum(r["rev"] for r in ref_r)
        info["alt_fwd"] = sum(not r["rev"] for r in alt_r)
        info["alt_rev"] = sum(r["rev"] for r in alt_r)
        out[label] = info

        # Background error rate: at flanking positions where the ref base is C,
        # count reads carrying T (candidate error signal), stratified by strand
        # and distance from read end. Window +/-50bp.
        flank = []
        for offset in list(range(-50, 0)) + list(range(1, 51)):
            p0 = POS0 + offset
            reads = []
            for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != p0:
                    continue
                for pr in col.pileups:
                    al = pr.alignment
                    if al.is_secondary or al.is_supplementary or al.is_duplicate:
                        continue
                    qpos = pr.query_position
                    if qpos is None or al.query_sequence is None:
                        continue
                    qlen = al.query_length or len(al.query_sequence)
                    reads.append(dict(base=al.query_sequence[qpos].upper(),
                                      bq=int(al.query_qualities[qpos]) if al.query_qualities else None,
                                      rev=bool(al.is_reverse), read1=al.is_read1,
                                      end_dist=min(qpos, qlen - 1 - qpos)))
            if not reads:
                continue
            refb = Counter(r["base"] for r in reads).most_common(1)[0][0]
            if refb != "C":
                flank.append(dict(offset=offset, ref=refb, depth=len(reads), t_mismatch=None))
                continue
            treads = [r for r in reads if r["base"] == "T" and (r["bq"] or 0) > 15]
            flank.append(dict(offset=offset, ref="C", depth=len(reads),
                              t_mismatch=len(treads),
                              t_fwd=sum(not r["rev"] for r in treads),
                              t_rev=sum(r["rev"] for r in treads),
                              t_end_dist=[r["end_dist"] for r in treads]))
        ct_windows = [f for f in flank if f["ref"] == "C"]
        tot_depth = sum(f["depth"] for f in ct_windows)
        tot_t = sum(f["t_mismatch"] or 0 for f in ct_windows)
        out[label]["flank_C_positions"] = sum(1 for f in ct_windows)
        out[label]["flank_total_C_depth"] = tot_depth
        out[label]["flank_T_mismatches"] = tot_t
        out[label]["flank_T_mismatch_positions"] = [f["offset"] for f in ct_windows if f["t_mismatch"]]
        out[label]["flank_detail"] = flank
        bam.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0262/custom_context.json", "w") as fh:
        json.dump(out, fh, indent=2)

    for label, info in out.items():
        print(f"== {label}")
        for k, v in info.items():
            if k == "flank_detail":
                continue
            print(f"  {k}: {v}")


if __name__ == "__main__":
    main()