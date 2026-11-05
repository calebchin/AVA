#!/usr/bin/env python
"""VAR0254 custom feature views (modified copy of the shared extractor).

Changes vs the original (all additions, nothing removed):
  1. Local-context pileup for tumor + normal in a +/-2bp window (neighbor
     base identities) to detect clustered / multi-base context errors.
  2. Mate support: for each alt read, whether its mate also overlaps the
     locus and what base the mate carries (independent-fragment corroboration).
  3. Insert-size comparison alt vs ref reads (fragment-size outliers).
  4. Reference-flanking sequence inferred from the pileup consensus (repeat/
     homopolymer context check via the reads themselves, no external ref).
  5. Per-read qpos within read (start-side vs end-side placement) for alt reads.
  6. Count of reads overlapping the locus by strand (coverage asymmetry check),
     and alt-vs-ref read-length distribution.
Reads only the two alignment files via bam_access (unchanged, blind).
"""
import argparse, json, os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam, chrom, pos1, window=2):
    """Full read-level dump at the site (+/- window), no filters."""
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qlen = aln.query_length or len(aln.query_sequence)
            qpos = pr.query_position
            d = dict(
                base=(aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None),
                bq=(int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None),
                mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                qpos=qpos, qlen=qlen,
                end_dist=(min(qpos, qlen - 1 - qpos) if qpos is not None else None),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                tlen=(aln.template_length if aln.is_proper_pair else None),
                mate_tid=aln.next_reference_id, mate_start=aln.next_reference_start,
                name=aln.query_name, nm=None,
                softclip=_softclip_len(aln),
            )
            try:
                d["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            rows.append(d)
    return rows


def context_cols(bam, chrom, pos1, window=2):
    """Per-column base counts for pos1-window .. pos1+window (primary, no filter)."""
    out = {}
    for off in range(-window, window + 1):
        p = pos1 + off - 1
        cnt = collections.Counter()
        cov = 0
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    cnt["DEL/SKIP"] += 1
                else:
                    cnt[a.query_sequence[q].upper()] += 1
                cov += 1
        out[off] = dict(pos=pos1 + off, sorted_bases=dict(cnt.most_common()), covered=cov)
    return out


def infer_flank(bam, chrom, pos1, k=6):
    """Infer reference sequence around pos from pileup consensus (reads only)."""
    seq = {}
    for off in range(-k, k + 1):
        p = pos1 + off - 1
        cnt = collections.Counter()
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                a = pr.alignment
                q = pr.query_position
                if q is not None and a.query_sequence and not (a.is_secondary or a.is_supplementary):
                    b = a.query_sequence[q].upper()
                    bq = int(a.query_qualities[q]) if a.query_qualities else 20
                    if bq >= 30:
                        cnt[b] += 1
        if cnt:
            base, n = cnt.most_common(1)[0]
            tot = sum(cnt.values())
            seq[off] = dict(ref_call=base, n=n, tot=tot, frac=round(n / tot, 3))
    s = "".join(seq[off]["ref_call"] for off in range(-k, k + 1) if off in seq)
    return dict(window=s, per_offset=seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ar = ap.parse_args()
    ref, alt = ar.ref.upper(), ar.alt.upper()
    rep = dict(chrom=ar.chrom, pos=ar.pos, ref=ref, alt=alt)

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = collect(bam, ar.chrom, ar.pos)
        prim = [r for r in rows if r["base"] is not None]
        ref_r = [r for r in prim if r["base"] == ref]
        alt_r = [r for r in prim if r["base"] == alt]
        cov_fwd = sum(1 for r in ref_r if not r["rev"])
        cov_rev = sum(1 for r in ref_r if r["rev"])
        rep[tag] = dict(
            primary_depth=len(prim), ref=len(ref_r), alt=len(alt_r),
            other_bases=dict(collections.Counter(r["base"] for r in prim if r["base"] not in (ref, alt))),
            coverage_fwd=cov_fwd, coverage_rev=cov_rev,
        )
        # alt read detail: qpos placement + mate analysis + insert size
        detail = []
        for r in alt_r:
            detail.append(dict(name=r["name"], rev=r["rev"], qpos=r["qpos"], qlen=r["qlen"],
                               end_dist=r["end_dist"], from_start=r["qpos"], to_end=r["qlen"] - 1 - (r["qpos"] or 0),
                               bq=r["bq"], mapq=r["mapq"], nm=r["nm"], softclip=r["softclip"],
                               tlen=r["tlen"], mate_start=r["mate_start"]))
        rep[tag]["alt_detail"] = detail
        rep[tag]["ref_tlen"] = dict(n=len([r for r in ref_r if r["tlen"] is not None]),
                                    mean=round(st.mean([abs(r["tlen"]) for r in ref_r if r["tlen"] is not None]), 1) if any(r["tlen"] is not None for r in ref_r) else None,
                                    median=round(st.median([abs(r["tlen"]) for r in ref_r if r["tlen"] is not None]), 1) if any(r["tlen"] is not None for r in ref_r) else None)
        rep[tag]["ref_nm"] = dict(mean=round(st.mean([r["nm"] for k, r in enumerate(ref_r) if r["nm"] is not None]), 2) if any(r["nm"] is not None for r in ref_r) else None,
                                  frac_nm_eq1=round(sum(1 for r in ref_r if r["nm"] == 1) / max(1, len(ref_r)), 3))
        rep[tag]["context_cols"] = context_cols(bam, ar.chrom, ar.pos)
        rep[tag]["flank_consensus"] = infer_flank(bam, ar.chrom, ar.pos)
        # mate corroboration: find pairs where both ends cover the locus
        mate_bases = rep[tag].get("mate_check", None)
        rep[tag]["mate_check"] = mate_bases
        bam.close()

    # mate corroboration needs both ends -> do a region fetch per sample
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        pairs = {}
        for a in bam.fetch(ar.chrom, ar.pos - 1, ar.pos):
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if a.query_sequence is None:
                continue
            pairs.setdefault(a.query_name, []).append(a)
        both = {}
        for name, lst in pairs.items():
            if len(lst) < 2:
                continue
            bases = set()
            for a in lst:
                for qpos, p in a.get_aligned_pairs(matches_only=True):
                    if p == ar.pos - 1:
                        bases.add((a.query_sequence[qpos].upper(), a.is_reverse))
            both[name] = [(b, "R" if rv else "F") for b, rv in bases]
        alt_mates = {n: v for n, v in both.items() if any(b == alt for b, _ in v)}
        rep[tag]["mate_check"] = dict(
            n_reads_overlapping=len(pairs),
            n_names_with_both_ends_at_site=len(both),
            names_with_alt_on_a_read=len(alt_mates),
            alt_read_names_with_both_ends=sorted(alt_mates.keys()),
            alt_pair_bases={n: v for n, v in alt_mates.items()},
        )
        bam.close()

    with open(ar.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print("custom features written:", ar.out)


if __name__ == "__main__":
    main()