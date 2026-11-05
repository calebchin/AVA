#!/usr/bin/env python
"""VAR0072 modified extractor (copy of scripts/extract_pileup_features.py).

Changes vs the shared script (kept read-only):
 1. Flank-window mismatch profile from the read's CIGAR (get_aligned_pairs with
    matches_only is unusable here -- no MD tag in these files): every query base
    in +/-25bp that disagrees with the reference, with distance-to-variant.
 2. Identity/BQ/strand/NM of the NORMAL "other" bases (which non-reference base
    are they? if T at low BQ, the site is noisy in the normal too).
 3. Mate/fragment details for tumor alt reads: qname, mate start, read length,
    base position within read, and local median BQ at that read position.
 4. Mismatch hotspot scan +/-40bp: any (pos,base) carried by >=2 primary reads.
Reference sequence comes from the header SQ M5-less coordinates via
cigartuples walking; bases are compared on the read's forward strand.
"""
import argparse, json, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

FLANK = 25
OTHER_SCAN = 40
FLANK_HALF = 80

COMP = str.maketrans("ACGTN", "TGCAN")


def cigar_pairs(aln):
    """[(ref_pos1based, query_pos0based)] for M/=/X ops only, forward-strand coords."""
    out = []
    rp = aln.reference_start          # 0-based
    qp = 0
    if aln.cigartuples is None:
        return out
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for k in range(l):
                out.append((rp + k, qp + k))
            rp += l; qp += l
        elif op == 2:  # D
            rp += l
        elif op == 1:  # I
            qp += l
        elif op == 4:  # S
            qp += l
        else:          # N, H, P
            if op == 3:
                rp += l
    return out


def fwd(aln):
    """Query seq/quals. SEQ in BAM is stored reference-oriented (SAM spec), so
    CIGAR query indices index query_sequence directly -- no complementing."""
    return aln.query_sequence, (list(aln.query_qualities) if aln.query_qualities is not None else None)


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    rows = []; flank_bases = {}; flank_quals = {}
    for aln in bam.fetch(chrom, pos0 - FLANK_HALF, pos0 + FLANK_HALF + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qlen = aln.query_length or len(aln.query_sequence or "")
        pairs = []
        rp0 = aln.reference_start
        qp0 = 0
        if aln.cigartuples is None:
            continue
        for op, l in aln.cigartuples:
            if op in (0, 7, 8):
                for k in range(l):
                    pairs.append((rp0 + k, qp0 + k))
                rp0 += l; qp0 += l
            elif op == 2:
                rp0 += l
            elif op == 1:
                qp0 += l
            elif op == 4:
                qp0 += l
            elif op == 3:
                rp0 += l
        if aln.is_reverse:
            posmap = {rp: qp for rp, qp in pairs}  # SEQ is reference-oriented; no flip
        else:
            posmap = dict(pairs)
        fs, fq = fwd(aln)
        qp = posmap.get(pos0)
        if qp is None or fs is None:
            continue  # skip del/skip, mirror base extractor's del_or_skip filter
        base = fs[qp].upper()
        bq = fq[qp] if fq else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        fb = {}; fq_ = {}
        for rp in range(max(aln.reference_start, pos0 - FLANK),
                        min((aln.reference_end or pos0), pos0 + FLANK + 1)):
            q = posmap.get(rp)
            if q is None:
                continue
            fb[rp] = fs[q].upper()
            fq_[rp] = fq[q] if fq else None
        key = f"{aln.query_name}|{int(aln.reference_start)}"
        flank_bases[key] = fb; flank_quals[key] = fq_
        local_q = [fq[q] for rp, q in posmap.items()
                   if abs(rp - pos0) <= 10 and fq is not None and q is not None]
        rows.append(dict(qname=aln.query_name, base=base, bq=bq,
                         mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                         ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or -1),
                         read_len=(aln.query_length or None), pos_in_read=qp,
                         nm=nm, key=key, proper=bool(aln.is_proper_pair),
                         mate_ref_start=(aln.next_reference_start or -1),
                         local_bq_med=(round(float(st.median(local_q)), 1) if local_q else None)))
    # consensus base per flank position (across all overlapping reads in window)
    from collections import Counter, defaultdict
    per_pos = defaultdict(list)
    for key, fb in flank_bases.items():
        for rp, b in fb.items():
            per_pos[rp].append(b)
    consensus = {rp: Counter(bs).most_common(1)[0] for rp, bs in per_pos.items()}
    for r in rows:
        fb = flank_bases[r["key"]]; fq_ = flank_quals[r["key"]]
        dev = []
        for rp, b in sorted(fb.items()):
            maj, n_maj = consensus[rp]
            if b != maj and len(per_pos[rp]) >= 10:
                dev.append(dict(d=rp - pos0, base=b, consensus=maj,
                                n_reads=len(per_pos[rp]), n_consensus=n_maj,
                                bq=fq_[rp]))
        r["flank_dev_from_consensus"] = dev
        del r["key"]
    ref_r = [r for r in rows if r["base"] == ref]
    alt_r = [r for r in rows if r["base"] == alt]
    oth_r = [r for r in rows if r["base"] not in (ref, alt)]
    return dict(depth=len(rows), ref=len(ref_r), alt=len(alt_r),
                other=dict(n=len(oth_r),
                           detail=[dict(qname=r["qname"], base=r["base"], bq=r["bq"],
                                        mapq=r["mapq"], rev=r["rev"], nm=r["nm"],
                                        local_bq_med=r["local_bq_med"], pos_in_read=r["pos_in_read"])
                                   for r in oth_r]),
                alt_table=[dict(qname=r["qname"], bq=r["bq"], mapq=r["mapq"], rev=r["rev"],
                                ref_start=r["ref_start"], ref_end=r["ref_end"],
                                read_len=r["read_len"], pos_in_read=r["pos_in_read"],
                                mate_ref_start=r["mate_ref_start"], nm=r["nm"],
                                local_bq_med=r["local_bq_med"], proper_pair=r["proper"],
                                flank_dev_n=len(r["flank_dev_from_consensus"]),
                                flank_dev_from_consensus=r["flank_dev_from_consensus"]) for r in alt_r],
                ref_flank_dev_stats=dict(
                    n_reads=len(ref_r),
                    dev_hist=Counter(len(r["flank_dev_from_consensus"]) for r in ref_r)),
                other_flank_dev=[dict(qname=r["qname"], flank_dev_n=len(r["flank_dev_from_consensus"]),
                                      flank_dev_from_consensus=r["flank_dev_from_consensus"])
                                 for r in oth_r])


def hotspot(bam, chrom, pos1):
    pos0 = pos1 - 1
    counts = {}
    for aln in bam.fetch(chrom, pos0 - OTHER_SCAN, pos0 + OTHER_SCAN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qlen = aln.query_length or len(aln.query_sequence or "")
        rp0 = aln.reference_start; qp0 = 0
        pairs = []
        if aln.cigartuples is None:
            continue
        for op, l in aln.cigartuples:
            if op in (0, 7, 8):
                for k in range(l):
                    pairs.append((rp0 + k, qp0 + k))
                rp0 += l; qp0 += l
            elif op == 2:
                rp0 += l
            elif op == 1:
                qp0 += l
            elif op == 4:
                qp0 += l
            elif op == 3:
                rp0 += l
        fs, _ = fwd(aln)
        if fs is None:
            continue
        for rp, qp in pairs:
            if abs(rp - pos0) > OTHER_SCAN:
                continue
            b = fs[qp].upper()
            counts.setdefault(rp, {}).setdefault(b, set()).add(aln.query_name)
    hs = []
    for rp, bases in sorted(counts.items()):
        for b, names in bases.items():
            if len(names) >= 2:
                hs.append(dict(pos=rp + 1, d=rp - pos0, alt=b, n_reads=len(names), qnames=sorted(names)[:8]))
    return hs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    out = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
               ref=a.ref.upper(), alt=a.alt.upper(), flank=FLANK, hotspot_scan=OTHER_SCAN)
    bt = bam_access.open_tumor()
    out["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt)
    out["tumor"]["mismatch_hotspots"] = hotspot(bt, a.chrom, a.pos)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt)
    out["normal"]["mismatch_hotspots"] = hotspot(bn, a.chrom, a.pos)
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()