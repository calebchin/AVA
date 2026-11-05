#!/usr/bin/env python
"""Custom extra-view analysis for VAR0023 (scratch, agent-owned).

Uses the shared bam_access helper (read-only) to derive features beyond the
stock extractor: ref-read NM baseline, window mismatch burden of alt vs ref
reads, overlapping-fragment concordance, and local consensus context.
"""
import os, sys, json, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr4", 66856003, "C", "A"
POS0 = POS1 - 1
W = 60  # window half-width in bp for local noise


def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr.alignment)
    return reads


def window_mismatches(aln, ref_seq_hint=None):
    """Count mismatched aligned bases within +/-W of the locus (excludes the variant base itself)."""
    mism = 0
    cov = 0
    if aln.query_sequence is None:
        return None, None
    for op, qlen in (aln.cigartuples or []):
        pass
    # walk aligned pairs
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return None, None
    for qpos, rpos, rb in pairs:
        if qpos is None or rpos is None or rb is None:
            continue
        if abs(rpos - POS0) > W:
            continue
        if rpos == POS0:
            continue  # variant base itself
        cov += 1
        qb = aln.query_sequence[qpos].upper()
        rbb = rb.upper()
        if qb != rbb:
            mism += 1
    return mism, cov


def analyze(name, bam):
    alns = collect(bam)
    out = dict(n_reads_view=len(alns))
    ref_r, alt_r = [], []
    for a in alns:
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        # find base at locus
        seq = a.query_sequence
        if seq is None:
            continue
        # locate query offset of POS0
        qpos = None
        for qp, rp in a.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = seq[qpos].upper()
        bq = a.query_qualities[qpos] if a.query_qualities is not None else None
        try:
            nmv = int(a.get_tag("NM"))
        except KeyError:
            nmv = None
        rec = dict(base=base, bq=bq, nm=nmv,
                   mapq=a.mapping_quality, rev=a.is_reverse, start=a.reference_start,
                   mean_bq=round(sum(a.query_qualities) / len(a.query_qualities), 1) if a.query_qualities else None)
        if base == REF:
            ref_r.append((a, rec))
        elif base == ALT:
            alt_r.append((a, rec))

    ref_nm = [r["nm"] for _, r in ref_r if r["nm"] is not None]
    alt_nm = [r["nm"] for _, r in alt_r if r["nm"] is not None]
    out["ref_nm_median"] = st.median(ref_nm) if ref_nm else None
    out["ref_nm_min"] = min(ref_nm) if ref_nm else None
    out["ref_nm_max"] = max(ref_nm) if ref_nm else None
    out["alt_nm_median"] = st.median(alt_nm) if alt_nm else None

    # window mismatch burden
    wm_ref, wm_alt = [], []
    for a, r in ref_r:
        m, cov = window_mismatches(a)
        if m is not None and cov:
            wm_ref.append(m / cov)
    for a, r in alt_r:
        m, cov = window_mismatches(a)
        if m is not None and cov:
            wm_alt.append(dict(frac=round(m / cov, 4), mism=m, cov=cov, start=r["start"],
                               rev=r["rev"], mapq=r["mapq"], bq=r["bq"], mean_bq=r["mean_bq"], nm=r["nm"]))
    out["ref_win_mismatch_frac_median"] = round(st.median(wm_ref), 4) if wm_ref else None
    out["ref_win_mismatch_frac_p90"] = round(sorted(wm_ref)[int(0.9 * len(wm_ref))], 4) if wm_ref else None
    out["alt_read_window_detail"] = wm_alt

    # alt reads: are mates / same-fragment reads consistent? look for the alt-read pairs' mates
    # and check local 5-mer context around the locus from ref reads consensus
    ctx = []
    for a, r in ref_r[:400]:
        for qp, rp in a.get_aligned_pairs():
            if rp is not None and POS0 - 2 <= rp <= POS0 + 2 and qp is not None:
                ctx.append((rp - POS0, a.query_sequence[qp].upper()))
    from collections import Counter
    for off in (-2, -1, 0, 1, 2):
        c = Counter(b for o, b in ctx if o == off)
        out[f"ctx_{off:+d}"] = c.most_common(3)
    out["alt_count_primary"] = len(alt_r)
    out["ref_count_primary"] = len(ref_r)
    return out


res = {}
bt = bam_access.open_tumor()
res["tumor"] = analyze("tumor", bt)
bt.close()
bn = bam_access.open_normal()
res["normal"] = analyze("normal", bn)
bn.close()

outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
with open(outp, "w") as fh:
    json.dump(res, fh, indent=2, default=str)
print(json.dumps(res, indent=2, default=str))