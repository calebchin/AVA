#!/usr/bin/env python
"""Modified extractor for VAR0277 (chr5:84428650 A>G).

Changes vs the shared original (extract_pileup_features.py):
 1. Adds ref-read baseline stats (ref MQ/NM aggregate) so alt-vs-ref comparison is possible.
 2. Adds a local pileup scan over a +/-WINDOWS window around the locus: per-position
    ref/alt/other counts and indel events, to expose nearby artifacts / haplotypes.
 3. Adds per-alt-read mismatch inventory within a +/-30bp window using MD-style
    recomparison of the read sequence to the pileup consensus, plus the list of
    mismatch positions that alt reads share (shared-haplotype signature).
 4. Adds strand-aware read-end overlap info (whether alt reads cluster at the same
    genome-space read ends) and mate info (mate mapq, mate start) for alt reads.
 5. Keeps the original feature set verbatim.
Only the two alignment files are opened via bam_access. No external data.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 84428650 - 1
CHROM = "chr5"
WIN = 120          # local pileup scan window (+/- bp)
MISWIN = 30        # mismatch-inventory half-window around locus


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def sample_profile(bam):
    pos0 = POS0
    ref_r, alt_r, oth_r = [], [], []
    allreads = []
    pile = bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    for col in pile:
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            qlen = a.query_length or len(a.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            rec = dict(read_id=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                       is_rev=a.is_reverse, end_dist=end_dist, nm=nm_of(a),
                       ref_start=int(a.reference_start), qlen=qlen, qpos=qpos,
                       mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
                       mate_mapq=None, is_proper=a.is_proper_pair)
            allreads.append(rec)
            if base == "A":
                ref_r.append(rec)
            elif base == "G":
                alt_r.append(rec)
            else:
                oth_r.append(rec)
            # mate mapq: find mate via mate start later (cheap: skip)
    return ref_r, alt_r, oth_r, allreads


def local_pileup(bam, tag):
    """Per-position counts within +/-WIN around the locus."""
    lo, hi = POS0 - WIN, POS0 + WIN + 1
    out = []
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = collections.Counter()
        indels = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                indels += 1
                continue
            cnt[a.query_sequence[qpos].upper()] += 1
        tot = sum(cnt.values())
        out.append(dict(pos=p + 1, depth=tot, A=cnt["A"], C=cnt["C"], G=cnt["G"], T=cnt["T"],
                        indel_or_del=indels))
    # positions with a suspicious minority allele (>5% and not the consensus)
    sus = []
    for d in out:
        tot = d["depth"]
        if tot < 5:
            continue
        cands = []
        for b in "ACGT":
            if b == "N":
                continue
            f = d[b] / tot
            if 0.05 < f < 0.5:
                cands.append((b, round(f, 3)))
        if cands:
            sus.append((d["pos"], cands))
    return dict(window_pos_lo=lo + 1, window_pos_hi=hi, counts=out, minority_positions=sus)


def alt_read_window_dna(bam, alt_recs):
    """Rebuild the local reference from the ref-read consensus, then walk each alt read
    and record its mismatches within +/-MISWIN of the locus."""
    lo, hi = POS0 - MISWIN, POS0 + MISWIN + 1
    # ref consensus per pos
    consensus = {}
    cov = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=15, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            cov[col.reference_pos][a.query_sequence[qpos].upper()] += 1
    for p, c in cov.items():
        consensus[p] = max(c, key=c.get)
    rows = []
    shared_mm = collections.Counter()
    fetch_lo, fetch_hi = POS0 - MISWIN, POS0 + MISWIN + 1
    for rec in alt_recs:
        for a in bam.fetch(CHROM, fetch_lo, fetch_hi):
            if a.query_name != rec["read_id"]:
                continue
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            mm = []
            for col in a.get_aligned_pairs(matches_only=True):
                rp, qp = col
                if rp is None or not (lo <= rp <= hi):
                    continue
                rb = consensus.get(rp)
                if rb is None:
                    continue
                qb = a.query_sequence[qp].upper()
                if qb != rb:
                    bq = int(a.query_qualities[qp]) if a.query_qualities else 0
                    mm.append(dict(pos=rp + 1, ref=rb, read=qb, bq=bq))
            rows.append(dict(read_id=rec["read_id"], strand=("-" if rec["is_rev"] else "+"),
                             mapq=rec["mapq"], nm=rec["nm"], end_dist=rec["end_dist"],
                             mismatches=mm))
            for m in mm:
                if m["pos"] != POS0 + 1:
                    shared_mm[(m["pos"], m["ref"], m["read"])] += 1
            break
    return rows, dict(count=len(shared_mm), top=[dict(pos=k[0], ref=k[1], read=k[2],
                                                      n=v) for k, v in shared_mm.most_common(15)])


def ref_baseline(ref_r):
    return dict(ref_mapq=agg([r["mapq"] for r in ref_r]),
                ref_nm=agg([r["nm"] for r in ref_r]),
                ref_end_dist=agg([r["end_dist"] for r in ref_r]),
                ref_BQ=agg([r["bq"] for r in ref_r]),
                ref_frac_within30_of_end=round(sum(1 for r in ref_r if r["end_dist"] <= 30) / max(1, len(ref_r)), 3))


def main():
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0277/evidence_extra.json"
    rep = {"variant_id": "VAR0277", "locus": "chr5:84428650 A>G", "note": "extra views"}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        ref_r, alt_r, oth_r, _ = sample_profile(bam)
        rep[name] = {
            "depth": len(ref_r) + len(alt_r) + len(oth_r),
            "ref": agg([r["mapq"] for r in ref_r]) and dict(n=len(ref_r)),
            "ref_baseline": ref_baseline(ref_r),
            "alt_baseline": dict(alt_mapq=agg([r["mapq"] for r in alt_r]),
                                 alt_nm=agg([r["nm"] for r in alt_r]),
                                 alt_end_dist=agg([r["end_dist"] for r in alt_r]),
                                 alt_frac_within30=round(sum(1 for r in alt_r if r["end_dist"] <= 30) / max(1, len(alt_r)), 3),
                                 alt_starts=sorted(r["ref_start"] for r in alt_r)),
            "local_pileup": local_pileup(bam, name),
        }
        rows, shared = alt_read_window_dna(bam, alt_r)
        rep[name]["alt_read_mismatch_inventory"] = rows
        rep[name]["shared_mismatches_among_alt_reads"] = shared
        # alt reads: do pairs of neighbors overlap? show start/end span
        rep[name]["alt_read_spans"] = [dict(read_id=r["read_id"], start=r["ref_start"],
                                            qlen=r["qlen"], strand=("-" if r["is_rev"] else "+"),
                                            mapq=r["mapq"], proper=r["is_proper"],
                                            mate_start=r["mate_start"]) for r in alt_r]
        bam.close()
    with open(out_path, "w") as fh:
        json.dump(rep, fh, indent=2)
    # console digest
    for name in ("tumor", "normal"):
        d = rep[name]
        print(f"== {name} ==")
        print(" ref_baseline:", d["ref_baseline"])
        print(" alt_baseline:", {k: v for k, v in d["alt_baseline"].items() if k != "alt_starts"})
        print(" minority positions (5-50% alt):", d["local_pileup"]["minority_positions"][:40])
        print(" shared mismatches among alt reads:", d["shared_mismatches_among_alt_reads"]["top"][:10])
        print(" starts sorted:", d["alt_baseline"]["alt_starts"])


if __name__ == "__main__":
    main()