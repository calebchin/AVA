#!/usr/bin/env python
"""VAR0129 custom extractor copy -- adds read-level forensic features.

Modifications vs the shared script (all additive; nothing shared was edited):
  A. alt_read_detail: full per-alt-read forensics -- read length, alt cycle
     position (and normalized), CIGAR at site, mate-overlap concordance (fetch
     the mate and read its base at the locus), neighbor BQs and neighbor
     mismatch bases vs local consensus.
  B. low_complexity_context: local consensus sequence +-12bp rebuilt from
     primary ref reads, to test homopolymer / simple-repeat context.
  C. neighbor_columns: per-column base counts (total / forward / reverse) for
     +-15bp, plus per-strand non-ref miscall rates at each column -> detects a
     neighboring variant or a strand-correlated miscall hot zone.
  D. mismatch_spectrum: for each alt read, every mismatch vs the local
     consensus within the read, typed (esp. C>T transitions); the same spectrum
     for ref reads as a baseline.
  E. normal_relaxed: any T-support in normal including low-BQ/ QC-failed /
     non-primary reads; and tumor non-primary reads carrying the alt.
Run with -I style purity: reads only bam_access + pysam.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def fetch_primary(bam, chrom, s, e):
    out = []
    for aln in bam.fetch(chrom, s, e):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        out.append(aln)
    return out


def aligned_pairs_map(aln):
    """ref_pos -> (qpos) for M/=/X ops."""
    m = {}
    if aln.cigartuples is None:
        return m
    qpos, rpos = 0, aln.reference_start
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for i in range(l):
                m[rpos + i] = qpos + i
            qpos += l; rpos += l
        elif op in (2, 3):
            rpos += l
        elif op in (1, 4):
            qpos += l
        elif op == 6:
            qpos += l; rpos += l
    return m


def build_consensus(bam, chrom, pos0, half):
    """base per ref column from primary ref-ish reads; returns {refpos: (base, depth)}.
    Also returns {refpos: {'f':Counter,'r':Counter}} per-strand counts (sequence
    bases are oriented on the read; flipped to reference orientation for 'r')."""
    cols = collections.defaultdict(collections.Counter)
    strands = collections.defaultdict(lambda: dict(f=collections.Counter(),
                                                   r=collections.Counter()))
    for aln in fetch_primary(bam, chrom, pos0 - half, pos0 + half + 1):
        m = aligned_pairs_map(aln)
        seq = aln.query_sequence
        rev = aln.is_reverse
        comp = str.maketrans("ACGTN", "TGCAN")
        for rp, qp in m.items():
            if pos0 - half <= rp <= pos0 + half and qp is not None:
                b = seq[qp].upper()
                cols[rp][b] += 1
                if rev:
                    strands[rp]["r"][b.translate(comp)] += 1
                else:
                    strands[rp]["f"][b] += 1
    cons = {}
    for rp, c in sorted(cols.items()):
        cons[rp] = (c.most_common(1)[0][0], sum(c.values()))
    return cons, cols, strands


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    ref, alt = a.ref.upper(), a.alt.upper()
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")

    for sample in ("tumor", "normal"):
        bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
        S = {}
        # ---- B: local context
        cons, cols, strands = build_consensus(bam, a.chrom, pos0, 12)
        ctx = "".join(cons.get(p, ("N", 0))[0] for p in range(pos0 - 12, pos0 + 13))
        S["local_context"] = dict(
            sequence_plus_strand=ctx, site_ref_observed=cons.get(pos0, (None, 0))[0],
            site_depth=cons.get(pos0, (None, 0))[1],
            homopolymer=(ref * 3 in ctx or alt * 3 in ctx))
        # ---- C: neighbor columns, per strand, +-15bp
        nb = []
        for p in range(pos0 - 15, pos0 + 16):
            c = cols.get(p, collections.Counter())
            sf = strands.get(p, {}).get("f", collections.Counter())
            sr = strands.get(p, {}).get("r", collections.Counter())
            tot = sum(c.values())
            cons_b = cons.get(p, ("N", 0))[0]
            nb.append(dict(pos=p + 1, consensus=cons_b, depth=tot,
                           counts=dict(c),
                           f_noncons=sum(v for b, v in sf.items() if b != cons_b),
                           f_depth=sum(sf.values()),
                           r_noncons=sum(v for b, v in sr.items() if b != cons_b),
                           r_depth=sum(sr.values())))
        S["neighbor_columns"] = nb
        # ---- A: alt read detail with mate check
        detail = []
        mism_spectrum = collections.Counter()
        for aln in fetch_primary(bam, a.chrom, pos0 - 1, pos0):
            m = aligned_pairs_map(aln)
            qp = m.get(pos0)
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            if base != alt:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            nb_bq = [int(aln.query_qualities[qp + d]) for d in (-2, -1, 1, 2)
                     if 0 <= qp + d < len(aln.query_qualities)]
            # mate concordance at this locus
            mate_base = None; mate_bq = None; mate_spans = False
            if aln.next_reference_start >= 0:
                try:
                    for maln in bam.fetch(a.chrom, pos0, pos0 + 1):
                        if maln.query_name == aln.query_name and maln.is_read1 != aln.is_read1 \
                           and not maln.is_secondary and not maln.is_supplementary:
                            mm = aligned_pairs_map(maln)
                            mqp = mm.get(pos0)
                            if mqp is not None:
                                mate_spans = True
                                mate_base = maln.query_sequence[mqp].upper()
                                mate_bq = int(maln.query_qualities[mqp]) \
                                    if maln.query_qualities is not None else None
                except Exception:
                    pass
            # mismatches vs consensus across whole read
            mms = []
            for rp, q in m.items():
                if rp in cons and cons[rp][1] >= 5:
                    rb = aln.query_sequence[q].upper()
                    cb = cons[rp][0]
                    if rb != cb:
                        mms.append(dict(refpos=rp + 1, readcycle=q, read_base=rb,
                                        consensus=cb, bq=int(aln.query_qualities[q])
                                        if aln.query_qualities is not None else None,
                                        change=f"{cb}>{rb}"))
            for x in mms:
                mism_spectrum[x["change"]] += 1
            detail.append(dict(
                name=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                read_len=qlen, alt_cycle=qp, alt_cycle_frac=round(qp / max(qlen - 1, 1), 3),
                bq=bq, neighbor_bqs=nb_bq, mapq=aln.mapping_quality,
                cigar=aln.cigarstring, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                ref_start=int(aln.reference_start), mate_spans_locus=mate_spans,
                mate_base=mate_base, mate_bq=mate_bq,
                mismatches=mms))
        S["alt_read_detail"] = detail
        S["alt_mismatch_spectrum"] = dict(mism_spectrum)
        # ---- D: baseline mismatch spectrum for ref reads (sample of 20)
        base_spectrum = collections.Counter()
        ref_list = []
        for aln in fetch_primary(bam, a.chrom, pos0 - 1, pos0):
            m = aligned_pairs_map(aln)
            qp = m.get(pos0)
            if qp is None:
                continue
            if aln.query_sequence[qp].upper() == ref:
                ref_list.append(aln)
        for aln in ref_list[:40]:
            m = aligned_pairs_map(aln)
            for rp, q in m.items():
                if rp in cons and cons[rp][1] >= 5:
                    rb = aln.query_sequence[q].upper()
                    if rb != cons[rp][0]:
                        base_spectrum[f"{cons[rp][0]}>{rb}"] += 1
        S["ref_read_mismatch_spectrum_sample40"] = dict(base_spectrum)
        # ---- E: relaxed normal / non-primary alt scan
        relaxed = dict(alt_any=0, alt_fwd=0, alt_rev=0)
        for aln in bam.fetch(a.chrom, pos0, pos0 + 1):
            m = aligned_pairs_map(aln)
            qp = m.get(pos0)
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() == alt:
                relaxed["alt_any"] += 1
                if aln.is_reverse: relaxed["alt_rev"] += 1
                else: relaxed["alt_fwd"] += 1
                if not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                    bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else -1
                    relaxed.setdefault("alt_primary_detail", []).append(
                        dict(name=aln.query_name, strand="-" if aln.is_reverse else "+",
                             bq=bq, mapq=aln.mapping_quality, dup=aln.is_duplicate,
                             qcfail=aln.is_qcfail))
        S["relaxed_alt_scan"] = relaxed
        rep[sample] = S
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps(rep, indent=2)[:200])


if __name__ == "__main__":
    main()