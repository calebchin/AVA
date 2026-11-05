#!/usr/bin/env python
"""VAR0238 custom extractor -- extends the shared pileup extractor with extra
read-level views. Reads ONLY the two alignment files via bam_access.

Additions vs the shared script (nothing in the shared script is changed):
  1. ref-read NM/mismatch baseline (to compare against alt-read burden)
  2. neighbor-window context: mismatches / indels within +/-10 bp of the locus,
     counted per read, split by ref-carriers vs alt-carriers
  3. identity/context of "other base" reads
  4. mate/fragment view of alt reads: mate position, pair overlap support,
     first-in-pair status, per-fragment molecule bookkeeping
  5. local sequence context at the locus ( +/-3 bp consensus from ref reads )
  6. binomial expectation of the alt count in the normal if the variant were
     germline heterozygous vs somatic at the observed tumor VAF
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = 10  # bp either side of the locus for context features


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam, chrom, pos0, pos1_incl):
    """Fetch primary reads spanning [pos0, pos1_incl] and walk them directly
    (aligned pairs) instead of via pileup, so we can see full read context."""
    recs = []
    for aln in bam.fetch(chrom, pos0, pos1_incl + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.query_sequence is None or aln.reference_start is None:
            continue
        # map locus -> query position
        pairs = aln.get_aligned_pairs()
        qpos = None
        for q, r in pairs:
            if r == pos0:
                qpos = q
                break
        if qpos is None:
            continue  # deletion/skip spanning the locus
        qlen = aln.query_length or len(aln.query_sequence)
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        # NM / indels within WINDOW of the locus
        nm = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            pass
        mism_window = 0
        indels_window = 0
        for q, r in pairs:
            if r is None or q is None:
                if r is not None and abs(r - pos0) <= WINDOW:
                    indels_window += 1  # D/N op inside window
                continue
            if abs(r - pos0) <= WINDOW:
                rb = aln.get_reference_sequence()  # not indexed per-position; skip
        # count query-vs-reference mismatches in window via read base vs reference base
        # use pileup-free approach: compare each aligned query base to reference base
        refseq = aln.get_reference_sequence().upper()
        for q, r in pairs:
            if q is None or r is None:
                continue
            if abs(r - pos0) <= WINDOW and r - aln.reference_start < len(refseq) and q < len(aln.query_sequence):
                if aln.query_sequence[q].upper() != refseq[r - aln.reference_start]:
                    mism_window += 1
        recs.append(dict(
            base=base, bq=bq, mapq=int(aln.mapping_quality), nm=nm,
            mism_window=mism_window, indels_window=indels_window,
            is_rev=bool(aln.is_reverse), is_dup=bool(aln.is_duplicate),
            proper_pair=bool(aln.is_proper_pair),
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
            qname=aln.query_name, read1=bool(aln.is_read1),
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
            qpos=qpos, qlen=qlen, softclip=_softclip_len(aln),
            ctx_l=(aln.query_sequence[max(0, qpos-3):qpos].upper()),
            ctx_r=(aln.query_sequence[qpos+1:qpos+4].upper()),
        ))
    return recs


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    recs = collect(bam, chrom, pos0, pos0)
    prim = [r for r in recs if not r["is_dup"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt)]
    out = dict(total=len(recs), primary=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
               vaf=round(len(alt_r)/max(1, len(ref_r)+len(alt_r)), 4))
    out["other_identities"] = Counter(r["base"] for r in oth_r)
    out["ref_nm_dist"] = dict(sorted(Counter(r["nm"] for r in ref_r).items()))
    out["alt_nm_dist"] = dict(sorted(Counter(r["nm"] for r in alt_r).items()))
    out["ref_mism_window"] = _agg([r["mism_window"] for r in ref_r])
    out["alt_mism_window"] = _agg([r["mism_window"] for r in alt_r])
    out["ref_indel_window"] = _agg([r["indels_window"] for r in ref_r])
    out["alt_indel_window"] = _agg([r["indels_window"] for r in alt_r])
    out["alt_softclip_reads"] = sum(1 for r in alt_r if r["softclip"] > 0)
    out["ref_softclip_reads"] = sum(1 for r in ref_r if r["softclip"] > 0)
    out["alt_contexts"] = Counter(f'{r["ctx_l"]}[{alt}]{r["ctx_r"]}' for r in alt_r)
    # fragment/molecule view of alt support
    frags = {}
    for r in alt_r:
        frags.setdefault(r["qname"], []).append(r)
    out["alt_distinct_qnames"] = len(frags)
    out["alt_reads_vs_fragments"] = dict(n_reads=len(alt_r), n_fragments=len(frags),
        frags_with_both_mates=len([f for f in frags.values() if len(f) >= 2]))
    out["alt_fragment_table"] = [
        dict(qname=q, n=len(v), mates=[dict(read1=m["read1"], strand=("-" if m["is_rev"] else "+"),
             start=m["ref_start"], mate_start=m["mate_start"], bq=m["bq"]) for m in v])
        for q, v in sorted(frags.items())[:60]]
    # distinct start positions (molecule bookkeeping)
    out["alt_distinct_starts"] = len({r["ref_start"] for r in alt_r})
    out["alt_start_positions"] = sorted(set(r["ref_start"] for r in alt_r))
    # read1/read2 split of alt support (both ends of fragments carrying alt?)
    out["alt_read1_count"] = sum(1 for r in alt_r if r["read1"])
    out["alt_read2_count"] = sum(1 for r in alt_r if not r["read1"])
    out["alt_fwd_rev"] = [sum(1 for r in alt_r if not r["is_rev"]), sum(1 for r in alt_r if r["is_rev"])]
    return out


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--tumor_vaf_hint", type=float, default=None,
                    help="tumor VAF observed by the base extractor, for binomial context")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rep = dict(locus=f"{a.chrom}:{a.pos}", ref=a.ref.upper(), alt=a.alt.upper())
    bt = bam_access.open_tumor()
    rep["tumor"] = profile(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper()); bt.close()
    bn = bam_access.open_normal()
    rep["normal"] = profile(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper()); bn.close()

    # binomial tail context: if the allele were germline het (~0.5), expected alt
    # reads in normal of this depth would be ~0.5*depth -- report that number and
    # the observed 0 count explicitly (no external annotation involved).
    ndepth = rep["normal"]["primary"]
    rep["normal_expectation"] = dict(
        normal_depth=ndepth, normal_alt_observed=rep["normal"]["alt"],
        expected_alt_if_germline_het=round(0.5*ndepth, 1),
        expected_alt_if_same_as_tumor_vaf=(round(a.tumor_vaf_hint*ndepth, 2) if a.tumor_vaf_hint else None))
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in rep.items() if k not in ("alt_fragment_table",)}, default=str, indent=1)[:6000])


if __name__ == "__main__":
    main()