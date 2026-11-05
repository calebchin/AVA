#!/usr/bin/env python
"""Custom deep-dive for VAR0320 chr16:19289714 C>T. Uses bam_access only (no external files).

Views:
  A. local reference context (majority vote of reads over +-20bp window)
  B. full mismatch map of the single alt read (all its mismatches vs local consensus)
  C. mate support for the alt read
  D. alt read flags / CIGAR
  E. local C>T noise at all other reference-C positions in +-10bp (tumor)
  F. background NM distribution of ref reads at locus
"""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 19289714, "C", "T"
POSO = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0320/deep.json"
W0, W1 = POSO - 30, POSO + 31


def is_usable(a):
    return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)


def local_consensus(bam):
    """Majority base per reference position in [W0, W1) from usable reads + coverage."""
    counts = {}
    for r in bam.fetch(CHROM, W0, W1):
        if not is_usable(r) or r.query_sequence is None or r.mapping_quality < 20:
            continue
        try:
            for q, p in r.get_aligned_pairs(matches_only=True):
                if p is not None and W0 <= p < W1:
                    counts.setdefault(p, {})[r.query_sequence[q].upper()] = \
                        counts.setdefault(p, {}).get(r.query_sequence[q].upper(), 0) + 1
        except Exception:
            continue
    cons = {}
    cov = {}
    for p, c in counts.items():
        b, n = max(c.items(), key=lambda kv: kv[1])
        cons[p] = b
        cov[p] = sum(c.values())
    return cons, cov


def read_mismatch_map(a, cons, sample_id):
    """Mismatches of read `a` vs local consensus (cons approximates truth)."""
    mm = []
    seq = a.query_sequence or ""
    quals = a.query_qualities
    try:
        pairs = a.get_aligned_pairs(matches_only=True)
    except Exception:
        pairs = []
    for q, p in pairs:
        if q is None or p is None or p not in cons:
            continue
        rb = cons[p]
        if seq[q].upper() != rb:
            mm.append(dict(ref_pos=p + 1, consensus=rb, read=seq[q].upper(),
                           q=int(quals[q]) if quals is not None else None,
                           dist_to_variant=p - POSO,
                           near_end_6=q <= 5 or q >= len(seq) - 6))
    return mm


def analyze_sample(bam):
    cons, cov = local_consensus(bam)
    ctx = "".join(cons.get(POSO + d, "?") for d in range(-15, 16))

    obs = []
    for col in bam.pileup(CHROM, POSO, POSO + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or not is_usable(a):
                continue
            obs.append(dict(a=a, base=(a.query_sequence[qpos].upper() if a.query_sequence else None),
                            qpos=qpos, qlen=len(a.query_sequence) if a.query_sequence else 0,
                            ref_start=int(a.reference_start)))

    refs = [o for o in obs if o["base"] == REF]
    alts = [o for o in obs if o["base"] == ALT]

    per_alt = []
    mate_support = []
    for o in alts:
        a = o["aln" if "aln" in o else "a"]
        nm = None
        try:
            nm = int(a.get_tag("NM"))
        except Exception:
            pass
        per_alt.append(dict(name=a.query_name, strand="-" if a.is_reverse else "+",
                            read1=not a.is_read2 if a.is_paired else None,
                            mapq=int(a.mapping_quality),
                            bq=int(a.query_qualities[o["qpos"]]) if a.query_qualities is not None else None,
                            qpos=o["qpos"], qlen=o["qlen"],
                            d5=o["qpos"], d3=o["qlen"] - 1 - o["qpos"],
                            ref_start=o["ref_start"] + 1,
                            mate_start=(None if a.next_reference_start is None else a.next_reference_start + 1),
                            nm=nm, cigar=a.cigarstring,
                            is_proper=a.is_proper_pair))
        mism = read_mismatch_map(a, cons, "tumor")
        per_alt[-1]["mismatches_vs_consensus"] = mism
        try:
            mate = None
            if a.is_paired:
                try:
                    mate = bam.mate(a)
                except (ValueError, StopIteration):
                    mate = None
        except (ValueError, StopIteration):
            mate = None
        ms = None
        if mate is not None and is_usable(mate) and mate.query_sequence:
            mm = None
            try:
                mn = int(mate.get_tag("NM"))
            except Exception:
                mn = None
            if mate.reference_start <= POSO < (mate.reference_end or 0):
                for q, p in mate.get_aligned_pairs(matches_only=True):
                    if p == POSO:
                        mm = mate.query_sequence[q].upper()
                        break
            ms = dict(covers=mm is not None, base=mm,
                      mate_start=int(mate.reference_start) + 1,
                      mate_mapq=int(mate.mapping_quality), mate_nm=mn,
                      mate_strand="-" if mate.is_reverse else "+")
        mate_support.append(dict(read=o["ref_start"] + 1, mate=ms))

    ref_nms = []
    for o in refs:
        try:
            ref_nms.append(int(o["a"].get_tag("NM")))
        except Exception:
            pass
    ref_nms_sorted = sorted(ref_nms)

    # local C>T noise at every reference-C in +-10bp
    local_noise = []
    for d in range(-10, 11):
        p = POSO + d
        rb = cons.get(p)
        if rb != REF:
            local_noise.append(dict(offset=d, ref=rb, alt_T=0, cov=cov.get(p)))
            continue
        nT = 0
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                if pr.query_position is None or not is_usable(pr.alignment):
                    continue
                if pr.alignment.query_sequence[pr.query_position].upper() == ALT:
                    nT += 1
        local_noise.append(dict(offset=d, ref=rb, alt_T=nT, cov=cov.get(p)))

    return dict(ref_context_31bp_center=ctx,
                coverage_by_offset={str(d): cov.get(POSO + d) for d in range(-5, 6)},
                alt_reads=per_alt, alt_mate_support=mate_support,
                ref_nm_bg=dict(n=len(ref_nms_sorted),
                               median=ref_nms_sorted[len(ref_nms_sorted) // 2] if ref_nms_sorted else None,
                               p90=ref_nms_sorted[int(0.9 * len(ref_nms_sorted))] if ref_nms_sorted else None,
                               max=ref_nms_sorted[-1] if ref_nms_sorted else None),
                local_noise=local_noise)


def main():
    bt = bam_access.open_tumor()
    out = dict(tumor=analyze_sample(bt))
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = analyze_sample(bn)
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()