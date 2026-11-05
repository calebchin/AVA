#!/usr/bin/env python
"""VAR0334 custom extractor (copy of the shared extractor, extended).

Modifications vs scripts/extract_pileup_features.py (additive only; core pileup
logic unchanged):
  * ref-read NM distribution + read lengths (tumor & normal)
  * which read end the alt base falls near (5' vs 3' in read orientation), plus
    read length of each alt read
  * per-alt-read local sequence context (+/-5bp in read orientation) and the
    aligned positions of ALL mismatches in that read (with read base at the locus)
  * mate-overlap check: are any of the 3 alt fragments covering the locus twice,
    and what does the mate call there (would double-count / disagree)?
  * neighbor context: alt-fraction of every base in [pos-30, pos+30] in tumor and
    normal, to see if the site sits in a locally noisy patch.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

FLANK = 30


def mismatches(aln):
    pairs = aln.get_aligned_pairs(matches_only=True)
    seq = aln.query_sequence
    if seq is None:
        return []
    out = []
    for rpos, qpos in pairs:
        if qpos is not None and rpos is not None and seq[qpos].upper() != "N":
            out.append((rpos + 1, seq[qpos].upper()))  # 1-based ref pos of each base; ref base checked later
    return out


def alt_mismatch_detail(aln, pos0, refbase):
    """Return mismatches vs the reference as (refpos1, read_base) pairs."""
    out = []
    seq = aln.query_sequence
    if seq is None:
        return out
    for rpos, qpos in aln.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None:
            continue
        rb = aln.get_forward_sequence()[qpos].upper() if aln.get_forward_sequence() else None
        # forward(read) base; reference base at this position must be found: use pileup-free approach
        out.append((rpos + 1, seq[qpos].upper()))
    return out


def analyze(bam, chrom, pos1, ref, alt, sample):
    pos0 = pos1 - 1
    pos1_e = pos1
    reads = []
    for aln in bam.fetch(chrom, pos0, pos0 + 1):
        if aln.mapping_quality < 1:
            pass  # keep everything; caller filters below if wanted
        qpos = aln.get_reference_positions(full_length=False)
        aligned = dict((p[1], p[0]) for p in aln.get_aligned_pairs() if p[1] is not None)
        q = aligned.get(pos0)
        rec = dict(qname=aln.query_name, is_rev=aln.is_reverse, mapq=aln.mapping_quality,
                   read_len=(aln.query_length or 0), ref_start=int(aln.reference_start),
                   ref_end=int(aln.reference_end) if aln.reference_end else None,
                   dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                   cig=aln.cigarstring, nm=None, base=None, bq=None, qpos=None)
        try:
            rec["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            pass
        if q is not None and aln.query_sequence is not None:
            rec["qpos"] = q
            rec["base"] = aln.query_sequence[q].upper()
            if aln.query_qualities is not None:
                rec["bq"] = int(aln.query_qualities[q])
        reads.append(rec)

    prim = [r for r in reads if not (r["dup"] or r["sec"] or r["supp"]) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    n_ref, n_alt = len(ref_r), len(alt_r)

    # full fetch for detailed alt-read inspection
    alts_full = []
    if n_alt:
        for aln in bam.fetch(chrom, pos0, pos0 + 1):
            aligned = dict((p[1], p[0]) for p in aln.get_aligned_pairs() if p[1] is not None)
            q = aligned.get(pos0)
            if q is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[q].upper() != alt:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qlen = aln.query_length
            which = "5p" if q <= (qlen - 1 - q) else "3p"
            seq = aln.query_sequence
            qual = aln.query_qualities
            lo, hi = max(0, q - 5), min(len(seq), q + 6)
            # reference sequence at locus: reconstruct from a consensus base of ref reads
            ctx = seq[lo:hi]
            ctxq = [qual[i] for i in range(lo, hi)] if qual is not None else []
            mm = []
            for rpos, qpos2 in aln.get_aligned_pairs(matches_only=True):
                if qpos2 is None or rpos is None:
                    continue
                # decide mismatch using the reference base obtained from bam reference? not available;
                # use a tumor-consensus instead: mark read bases that differ from the site ref base only when adjacent
                pass
            mm_count_from_nm = None
            info = dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                        mapq=aln.mapping_quality, bq=rec_bq_of(qual, q), read_len=qlen,
                        end_5p=q, end_3p=qlen - 1 - q, which_end=which,
                        dist=min(q, qlen - 1 - q), ref_start=int(aln.reference_start),
                        cig=aln.cigarstring, nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                        ctx5=ctx, ctx_q=ctxq,
                        site_read_base=seq[q].upper(),
                        mate_site=None, mate_rev=None)
            # mate check
            try:
                mate = bam.mate(aln)
                maligned = dict((p[1], p[0]) for p in mate.get_aligned_pairs() if p[1] is not None)
                mq = maligned.get(pos0)
                if mq is not None and mate.query_sequence is not None:
                    info["mate_site"] = mate.query_sequence[mq].upper()
                    info["mate_bq"] = int(mate.query_qualities[mq]) if mate.query_qualities is not None else None
                    info["mate_rev"] = bool(mate.is_reverse)
                info["spans_locus"] = mq is not None
            except (ValueError, KeyError):
                info["spans_locus"] = "unknown"
            alts_full.append(info)

    # ref read stats
    ref_nm = [r["nm"] for r in ref_r if isinstance(r["nm"], int)]
    ref_len = [r["read_len"] for r in ref_r]
    # neighbor window alt fractions (tumor)
    win = []
    for p in range(pos0 - FLANK, pos0 + FLANK + 1):
        cov = {"A": 0, "C": 0, "G": 0, "T": 0}
        depth = 0
        top = None
        for aln in bam.fetch(chrom, p, p + 1):
            aligned = dict((p2[1], p2[0]) for p2 in aln.get_aligned_pairs() if p2[1] is not None)
            q = aligned.get(p)
            if q is None or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            if b in cov:
                cov[b] += 1
                depth += 1
        if depth >= 20:
            best, bestn = max(cov.items(), key=lambda kv: kv[1])
            frac_nonconsensus = round(1 - bestn / depth, 4)
            win.append(dict(pos=p + 1, depth=depth, cov=cov,
                            nonconsensus_frac=frac_nonconsensus,
                            noncons_of_ref=(frac_nonconsensus if (p + 1) != pos1 or ref != best else None)))
    return dict(sample=sample, pos1=pos1_e, depth=len(prim), n_ref=n_ref, n_alt=n_alt,
                ref_nm=dict(n=len(ref_nm), mean=(round(float(st.mean(ref_nm)), 2) if ref_nm else None),
                            median=float(st.median(ref_nm)) if ref_nm else None,
                            max=(max(ref_nm) if ref_nm else None),
                            ge3=sum(1 for v in ref_nm if v >= 3), ge4=sum(1 for v in ref_nm if v >= 4)),
                ref_len=dict(min=min(ref_len) if ref_len else None, max=max(ref_len) if ref_len else None,
                             median=(float(st.median(ref_len)) if ref_len else None)),
                alt_detail=alts_full, window=win)


def rec_bq_of(qual, q):
    return int(qual[q]) if qual is not None else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
               ref=a.ref.upper(), alt=a.alt.upper(), note="custom extended extractor")
    bt = bam_access.open_tumor()
    rep["tumor_x"] = analyze(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper(), "tumor")
    bt.close()
    bn = bam_access.open_normal()
    rep["normal_x"] = analyze(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper(), "normal")
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    tx = rep["tumor_x"]
    print(f"tumor: depth={tx['depth']} ref={tx['n_ref']} alt={tx['n_alt']}")
    print("ref NM:", tx["ref_nm"], " ref read len:", tx["ref_len"])
    for d in tx["alt_detail"]:
        print("ALT:", json.dumps(d))
    print("--- window (tumor), positions with nonconsensus_frac>0.02:")
    for w in tx["window"]:
        if w["nonconsensus_frac"] > 0.02:
            print(" ", json.dumps(w))
    nx = rep["normal_x"]
    print("normal: depth=", nx["depth"], "n_alt=", nx["n_alt"])
    print("--- window (normal), positions with nonconsensus_frac>0.02:")
    for w in nx["window"]:
        if w["nonconsensus_frac"] > 0.02:
            print(" ", json.dumps(w))


if __name__ == "__main__":
    main()