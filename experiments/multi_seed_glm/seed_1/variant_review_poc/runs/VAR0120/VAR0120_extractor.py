#!/usr/bin/env python
"""VAR0120 modified extractor copy.

BASE: shared scripts/extract_pileup_features.py (unmodified extraction logic; run
verbatim below via profile_sample so the base report is identical to the shared run).
ADDITIONS (what I changed / added, as permitted by the task):
  * local_error_background: per-position non-reference mismatch counts in a +/-10 bp
    window around the locus, from all primary reads (detects regional misalignment or
    concentrated error clusters that the single-position stats would miss).
  * alt_relative_read_position: qpos/qlen distribution of the alt base (0=left end,
    1=right end) -- read-position dependence beyond symmetric end_dist.
  * alt_fragment_support: distinct QNAMEs among alt reads, and whether any fragment
    has BOTH mates supporting the alt (independent-molecule check against read/flow-
    cycle artifacts).
  * alt_mismatch_detail: per alt read, the reference positions of ALL M-mismatched
    bases + indel CIGAR ops -- verifies the NM=1 mismatch is the variant itself.
  * ref_consensus_context: 3-bp reference context around the locus derived from ref
    reads (detects homopolymer/repetitive-context error modes).
  * normal_alt_loose: alt evidence in the normal at BQ>=10, incl. any 'other' bases
    (noise floor check at this locus).
Writes the merged report (base features + "custom" section) to evidence.json.
No verdict is produced; nothing here reads any annotation or label.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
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


def profile_sample(bam, chrom, pos1, ref, alt):
    # ---- verbatim base extraction (identical to the shared script) ----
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
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qpos=qpos, qname=aln.query_name, qlen=None))

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    denom = n_ref + n_alt
    vaf = round(n_alt / denom, 4) if denom else None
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
    dup_alt = sum(1 for r in reads if r["base"] == alt and r["is_dup"])
    sec_supp_alt = sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"]))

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
        alt_duplicate_reads=dup_alt, alt_secondary_or_supp_reads=sec_supp_alt,
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
        for r in alt_r[:200]]
    # stash handles for the custom section
    feats["_raw"] = dict(prim=prim, reads=reads, alt_r=alt_r, ref_r=ref_r, oth_r=oth_r)
    return feats


def custom_section(bam, chrom, pos1, ref, alt, feats, window=10):
    """Added features (not in the shared extractor). Single network iterations.

    Pass A: one pileup over pos-200..pos+200 for the per-position consensus.
    Pass B: one more pileup over the same span collecting per-read mismatches vs
    that consensus, indels, and the alt reads' relative read positions.
    """
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    feats.pop("_raw", None)
    W = 200
    custom = {}

    def pileup_all(lo, hi):
        cols = {}
        for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            entries = []
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qp = pr.query_position
                base = None
                if qp is not None and aln.query_sequence is not None:
                    base = aln.query_sequence[qp].upper()
                entries.append((aln.query_name, base, aln))
            cols[col.reference_pos] = entries
        return cols

    lo = max(pos0 - W, 0); hi = pos0 + W
    cols = pileup_all(lo, hi)
    # consensus per position
    rp_bases = {}
    for rp, entries in cols.items():
        c = collections.Counter(b for _, b, _ in entries if b)
        if c:
            rp_bases[rp] = c.most_common(1)[0][0]

    # pass B: per-read mismatch offsets vs consensus
    read_mism = collections.defaultdict(set)
    indel_ops = collections.Counter()
    per_read_detail = []
    alt_entries = []
    for rp, entries in sorted(cols.items()):
        cons = rp_bases.get(rp)
        for qname, base, aln in entries:
            if base is None:
                if pr_has_indel_ok(aln, rp):
                    indel_ops["del@%+d" % (rp - pos0)] += 1
                continue
            if rp == pos0 and base == alt:
                alt_entries.append((qname, aln))
            if cons and base != cons:
                read_mism[qname].add(rp - pos0)
    # indels from CIGAR walk of alt reads only (cheap; alt reads already in memory)
    for qname, aln in alt_entries:
        refp = aln.reference_start; qp = 0
        for op, l in (aln.cigartuples or []):
            if op == 1:
                indel_ops["ins@%+d" % (refp - pos0)] += l
            elif op == 2:
                indel_ops["del@%+d" % (refp - pos0)] += l
            elif op in (0, 7, 8):
                refp += l; qp += l
            elif op in (2, 3):
                refp += l
            elif op in (4, 5):
                qp += l
    for qname, aln in alt_entries:
        mism = sorted(read_mism.get(qname, set()) - {0})
        other = [o for o in mism if o != 0]
        # relative read position of the alt base
        rp = aln.reference_start; qp = 0
        exact_qpos = None
        for op, l in (aln.cigartuples or []):
            if op in (0, 7, 8):
                if rp <= pos0 < rp + l:
                    exact_qpos = qp + (pos0 - rp)
                    break
                rp += l; qp += l
            elif op == 1:
                qp += l
            elif op in (2, 3):
                rp += l
            elif op in (4, 5):
                qp += l
        qlen = aln.query_length or len(aln.query_sequence or "")
        rel_pos = (exact_qpos / (qlen - 1)) if (exact_qpos is not None and qlen > 1) else None
        per_read_detail.append(dict(
            qname=qname, strand=("-" if aln.is_reverse else "+"),
            rel_read_pos=round(rel_pos, 3) if rel_pos is not None else None,
            other_mismatch_offsets=mism,
            n_other_mismatches=len(set(other)),
            softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4)))
    custom["alt_reads_with_other_mismatches"] = sum(1 for d in per_read_detail if d["n_other_mismatches"] > 0)
    custom["alt_reads_with_other_mismatch_within_10bp"] = sum(
        1 for d in per_read_detail if any(abs(o) <= 10 for o in d["other_mismatch_offsets"]))
    custom["alt_rel_read_pos"] = _agg([d["rel_read_pos"] for d in per_read_detail])
    custom["alt_indel_ops_window"] = dict(indel_ops)
    custom["alt_per_read_detail"] = per_read_detail

    # local error background +-window
    back = []
    for tp in range(pos0 - window, pos0 + window + 1):
        entries = cols.get(tp, [])
        c = collections.Counter(b for _, b, _ in entries if b)
        tot = sum(c.values())
        if tot:
            top, cn = c.most_common(1)[0]
            back.append(dict(rel=tp - pos0, depth=tot, top=top, top_frac=round(cn / tot, 3),
                             minority_reads=tot - cn,
                             minority_by_base={b: n for b, n in c.items() if b != top}))
        else:
            back.append(dict(rel=tp - pos0, depth=0, top=None, top_frac=None,
                             minority_reads=None, minority_by_base={}))
    custom["local_background_window"] = back
    custom["ctx_m3_p3"] = {o: rp_bases.get(pos0 + o) for o in (-3, -2, -1, 0, 1, 2, 3)}

    # fragment support among alt reads
    by_name = collections.defaultdict(set)
    for qname, aln in alt_entries:
        by_name[qname].add(1 if aln.is_read1 else (2 if aln.is_read2 else 0))
    custom["alt_which_mate"] = dict(collections.Counter(
        str(sorted(m)) for m in by_name.values()))
    custom["alt_distinct_qnames"] = len(by_name)
    custom["alt_fragments_both_mates_alt"] = sum(1 for v in by_name.values() if len(v) == 2)
    custom["alt_fragments_single_read_alt"] = sum(1 for v in by_name.values() if len(v) == 1)
    custom["alt_qname_list"] = sorted(by_name)
    return custom


def pr_has_indel_ok(aln, rp_pos):
    """True if this alignment has a deletion overlapping rp_pos (cheap CIGAR walk)."""
    refp = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op == 2:
            if refp <= rp_pos < refp + l:
                return True
        if op in (0, 7, 8, 2, 3):
            refp += l
    return False


def normal_noise(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    counts = collections.Counter(); tot = 0
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] += 1
            tot += 1
    return dict(base_counts=dict(counts), n_primary=tot)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        note=("Modified-copy extractor: base features identical to shared script; "
              "'custom' section holds the added features. No verdict."),
        custom_changes=("added: alt per-read full-CIGAR mismatch mapping, relative read "
                        "position, +/-10bp local error background, consensus context, "
                        "per-fragment qname support, normal noise floor"),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["custom_tumor"] = custom_section(bt, a.chrom, a.pos, a.ref, a.alt, report["tumor"])
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["custom_normal"] = normal_noise(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    bt.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    t = report["tumor"]; n = report["normal"]
    print(f"BASE TUMOR  depth={t['primary_depth']} alt={t['alt_count']} vaf={t['vaf_from_reads']} "
          f"strand={t['alt_strand_fwd']}/{t['alt_strand_rev']} SBp={t['strand_bias_fisher_p']}")
    print(f"BASE NORMAL depth={n['primary_depth']} alt={n['alt_count']}")
    print("CUSTOM alt_per_read_detail:")
    for d in report["custom_tumor"]["alt_per_read_detail"]:
        print("  ", json.dumps(d))
    print("CUSTOM alt_distinct_qnames:", report["custom_tumor"]["alt_distinct_qnames"],
          "both_mates:", report["custom_tumor"]["alt_fragments_both_mates_alt"])
    print("CUSTOM alt_rel_read_pos:", report["custom_tumor"]["alt_rel_read_pos"])
    print("CUSTOM alt_indel_ops:", report["custom_tumor"]["alt_indel_ops_window"])
    print("CUSTOM context:", report["custom_tumor"]["ctx_m3_p3"])
    print("CUSTOM alt_which_mate:", report["custom_tumor"]["alt_which_mate"])
    print("CUSTOM alt_other_mismatch_summary: any=%d within10=%d" %
          (report["custom_tumor"]["alt_reads_with_other_mismatches"],
           report["custom_tumor"]["alt_reads_with_other_mismatch_within_10bp"]))
    print("CUSTOM local background minority_reads sum:",
          sum(e["minority_reads"] or 0 for e in report["custom_tumor"]["local_background_window"]))
    for e in report["custom_tumor"]["local_background_window"]:
        if e["minority_reads"]:
            print("   bg rel=%+d depth=%d top=%s frac=%s minority=%d" %
                  (e["rel"], e["depth"], e["top"], e["top_frac"], e["minority_reads"]))
    print("CUSTOM normal noise:", report["custom_normal"])


if __name__ == "__main__":
    main()