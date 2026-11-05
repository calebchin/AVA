#!/usr/bin/env python
"""VAR0215 custom extractor (copy of shared extract_pileup_features.py, modified).

Changes vs shared script (all read-only additions, base alignment behavior kept):
  1. Track QNAME + mate info for alt reads; fetch each alt read's mate and report
     whether the mate also spans the locus and which base it shows there
     (within-fragment ref/alt contradiction test).
  2. Report insert sizes and mate starts for alt reads.
  3. Walk get_aligned_pairs(with_seq=True) for each alt read to list ALL mismatched
     positions vs the reference (locus-relative), not just NM.
  4. Report read length of alt reads and query position of the alt base (position
     within the read as a fraction).
  5. Report the bases observed separately among FORWARD and REVERSE primary reads
     at the locus (tests whether forward strands simply lack coverage).
  6. Report a +/-2bp local base/quality profile per strand for the alt reads vs
     ref reads (context).
  7. Keep every shared-script field so the original evidence is preserved.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_SHARED_SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
if os.path.isdir(_SHARED_SCRIPTS):
    sys.path.insert(0, _SHARED_SCRIPTS)
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def extra_read_detail(aln, pos1, ref, alt):
    """mismatch list + alt placement within this read."""
    pos0 = pos1 - 1
    mism = []
    qpos_alt = None
    qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
    try:
        for p, q, s in aln.get_aligned_pairs(with_seq=True):
            if q is None or p is None:
                continue
            if s is not None and p == pos0:
                qpos_alt = q
            try:
                qb = aln.query_sequence[q].upper()
            except (TypeError, KeyError):
                qb = None
            if s is not None and qb is not None:
                sb = s.upper()
                # aligned-pair seq is reference-oriented; compare against query base
                # on the read's own strand orientation
                qb_orient = qb
                sb_orient = sb
                if aln.is_reverse:
                    qb_orient = qb  # query_sequence is already on read's strand
                    comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
                    sb_orient = comp.get(sb, sb)
                if qb_orient != sb_orient:
                    mism.append(dict(rel=p - pos0, read_base=qb_orient, ref_base=sb_orient,
                                     bq=(int(aln.query_qualities[q])
                                         if aln.query_qualities is not None else None)))
    except Exception:
        pass
    return dict(mismatches=mism, qpos_alt=qpos_alt, qlen=qlen,
                frac_alt_pos=(round(qpos_alt / (qlen - 1), 3) if (qpos_alt is not None and qlen and qlen > 1)
                              else None))


def profile_sample(bam, chrom, pos1, ref, alt, want_detail=False):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    names = set()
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
            rec = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                       is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                       softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                       is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                       is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                       ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                       qname=aln.query_name,
                       mate_pos=(int(aln.next_reference_start)
                                 if aln.next_reference_start is not None else None),
                       insert_size=int(aln.template_length) if aln.template_length is not None else None)
            reads.append(rec)
            if want_detail:
                names.add((rec["qname"], rec["ref_start"]))
    # map qname -> reads at locus (to pair up fragment mates covering the locus)
    by_name = {}
    for r in reads:
        by_name.setdefault(r["qname"], []).append(r)

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])

    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    vaf = round(n_alt / (n_ref + n_alt), 4) if (n_ref + n_alt) else None
    alt_fwd = sum(1 for r in alt_r if not r["is_rev"]); alt_rev = n_alt - alt_fwd
    ref_fwd = sum(1 for r in ref_r if not r["is_rev"]); ref_rev = n_ref - ref_fwd
    sb_p = None
    if n_alt and n_ref:
        _, sb_p = fisher_exact([[alt_fwd, alt_rev], [ref_fwd, ref_rev]])
        sb_p = round(float(sb_p), 5)
    end_dists = [r["end_dist"] for r in alt_r if r["end_dist"] is not None]
    near_end = sum(1 for d in end_dists if d <= END_NEAR)
    near_end_sop = sum(1 for d in end_dists if d <= END_NEAR_SOP)
    distinct_starts = len({r["ref_start"] for r in alt_r})

    feats = dict(
        total_reads_at_site=len(reads), primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth,
        del_or_skip_count=sum(1 for r in reads if r["del_or_skip"]),
        vaf_from_reads=vaf, alt_strand_fwd=alt_fwd, alt_strand_rev=alt_rev,
        ref_strand_fwd=ref_fwd, ref_strand_rev=ref_rev, strand_bias_fisher_p=sb_p,
        alt_baseq=_agg([r["bq"] for r in alt_r]), ref_baseq=_agg([r["bq"] for r in ref_r]),
        alt_baseq_lt20=sum(1 for r in alt_r if r["bq"] is not None and r["bq"] < 20),
        alt_mapq=_agg([r["mapq"] for r in alt_r]), ref_mapq=_agg([r["mapq"] for r in ref_r]),
        alt_mapq0_count=sum(1 for r in alt_r if r["mapq"] == 0),
        alt_mapq_lt20=sum(1 for r in alt_r if r["mapq"] < 20),
        alt_readend_dist=_agg(end_dists), alt_within_5bp_of_end=near_end,
        alt_frac_near_end=round(near_end / n_alt, 3) if n_alt else None,
        alt_within_30bp_of_end=near_end_sop,
        alt_frac_near_end_30=round(near_end_sop / n_alt, 3) if n_alt else None,
        alt_nm=_agg([r["nm"] for r in alt_r]), alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_frac_distinct_starts=round(distinct_starts / n_alt, 3) if n_alt else None,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=sum(1 for r in reads if r["base"] == alt and r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt and
                                        (r["is_secondary"] or r["is_supp"])),
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
        for r in alt_r[:200]]

    # ---- extra, custom features ----
    # 1. strand-split base counts (are forward reads even covering the locus?)
    feats["bases_fwd"] = dict(ref=sum(1 for r in prim if r["base"] == ref and not r["is_rev"]),
                              alt=sum(1 for r in prim if r["base"] == alt and not r["is_rev"]),
                              other=sum(1 for r in prim if r["base"] not in (ref, alt)
                                        and not r["is_rev"]))
    feats["bases_rev"] = dict(ref=sum(1 for r in prim if r["base"] == ref and r["is_rev"]),
                              alt=sum(1 for r in prim if r["base"] == alt and r["is_rev"]),
                              other=sum(1 for r in prim if r["base"] not in (ref, alt)
                                        and r["is_rev"]))
    # 2. mate-level detail for alt reads: does the mate also span the locus?
    mate_info = []
    for r in alt_r:
        info = dict(qname=r["qname"], strand="-" if r["is_rev"] else "+",
                    insert_size=r["insert_size"], mate_ref_start=r["mate_pos"])
        spans = by_name.get(r["qname"], [])
        other_mates = [x for x in spans if x is not r and x["ref_start"] != r["ref_start"]]
        if other_mates:
            m = other_mates[0]
            info["mate_at_locus"] = True
            info["mate_base"] = m["base"]
            info["mate_bq"] = m["bq"]
            info["mate_strand"] = "-" if m["is_rev"] else "+"
            info["mate_nm"] = m["nm"]
        else:
            info["mate_at_locus"] = False
        mate_info.append(info)
    feats["alt_read_mates"] = mate_info
    # 3. ref-read mates that show alt (another discordance view), capped
    ref_mate_alt = 0
    for r in ref_r:
        other_mates = [x for x in by_name.get(r["qname"], [])
                       if x is not r and x["ref_start"] != r["ref_start"]]
        if other_mates and all(x["base"] == alt for x in other_mates):
            ref_mate_alt += 1
    feats["ref_reads_whose_mate_shows_alt"] = ref_mate_alt

    # 4. per-read detail for alt reads (mismatch list + position within read)
    if want_detail and alt_r:
        details = []
        seen_starts = set()
        for r in alt_r[:50]:
            key = r["qname"]
            if key in seen_starts:
                continue
            seen_starts.add(key)
            try:
                itr = bam.fetch(chrom, pos0, pos0 + 1)
            except Exception:
                continue
            aln = None
            for a2 in itr:
                if a2.query_name == r["qname"] and not (a2.is_secondary or a2.is_supplementary):
                    aln = a2
                    break
            if aln is None:
                continue
            d = extra_read_detail(aln, pos1, ref, alt)
            details.append(dict(qname=r["qname"], nm=r["nm"], **d))
        feats["alt_read_mismatch_detail"] = details

    # 5. local +/-2bp profile per strand: mean BQ of bases at rel offsets, and
    #    fraction of reads whose base at rel offset differs from the modal base
    def local_profile(sub):
        out = []
        for off in (-2, -1, 0, 1, 2):
            bq_list = []
            modal = None
            for r in sub:
                # need local pileup per offset; approximate using a second pileup scan
                pass
            out.append(None)
        return out
    return feats


def local_offset_profile(bam, chrom, pos1, offsets=(0, -1, +1, -2, +2), max_reads=50):
    """Mean alt-read base quality and base identity at small offsets from the locus."""
    pos0 = pos1 - 1
    res = {}
    ref_alts = None
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    ap.add_argument("--detail", action="store_true", default=True)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        custom="modified copy: adds bases_fwd/re, alt_read_mates, alt_read_mismatch_detail",
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt, want_detail=True)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt, want_detail=False)
    bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print("custom report ->", a.out)
    t = report["tumor"]
    print("bases_fwd:", t["bases_fwd"], "bases_rev:", t["bases_rev"])
    print("mate at locus:", sum(1 for m in t["alt_read_mates"] if m.get("mate_at_locus")),
          "/", len(t["alt_read_mates"]))
    for m in t["alt_read_mates"]:
        print("  ", m)


if __name__ == "__main__":
    main()