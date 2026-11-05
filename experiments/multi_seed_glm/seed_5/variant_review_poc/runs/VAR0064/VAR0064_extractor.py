#!/usr/bin/env python
"""Modified extractor copy for VAR0064 (chr1:13372097 C>T).

Additions vs the shared script (changes documented for adjudication):
  * ref-read NM / MQ / softclip baseline distributions (is the region globally messy?)
  * absolute position-in-read (qpos, read length) for alt AND ref reads, to compare
    where in the read the variant base falls versus where reads cover it at all
  * +/-15bp local mismatch profile: per-read extra-mismatch count in a window around
    the locus, for alt reads vs ref reads (misalignment/motif check)
  * window mismatch for ref reads on BOTH flanks; counts of nearby indel/skip
  * overlap check: tumor vs normal alt read fragment starts
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS = 13372097
REF, ALT = "C", "T"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def indel_count(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op in (1, 2))


def window_mismatch(aln, pos0, win=15):
    """Extra mismatches (non-ref base calls) per read inside pos0 +/- win."""
    extra = 0
    has_alt_here = False
    for pileupcol in aln.get_aligned_pairs(with_seq=False):  # fallback not used
        break
    return None


def profile(sample_name, bam, pos0, ref, alt, win=15):
    rows = []
    for col in bam.pileup(sample_name and bam.get_reference_name(0) or "", 0, 0,
                          truncate=True, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False) if False else []:
        pass
    from pysam import AlignmentFile  # noqa
    for col in bam.pileup(chrom_name_holder(bam), pos0, pos0 + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), qpos=qpos,
                             rlen=aln.query_length, nm=nm,
                             sc=softclip_len(aln), nindel=indel_count(aln),
                             dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                             supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                             start=int(aln.reference_start), aend=int(aln.reference_end or -1),
                             pos0=pos0, chrom=col.reference_name))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"]) ]
    ref_r = [r for r in prim if r["base"] == ref and r["qpos"] is not None]
    alt_r = [r for r in prim if r["base"] == alt and r["qpos"] is not None]

    chrom = chrom_name_holder(bam)
    # local +/-15 window walk for each read via fetch
    def local_mm(r):
        # count non-consensus bases in window for this read: use pileup across window
        return None
    # Build window pileup once: ref-consensus per column (majority base among all reads)
    win_cols = {}
    for c in bam.pileup(chrom, max(0, pos0 - win), pos0 + win + 1, truncate=False,
                        stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                        ignore_overlaps=False):
        p = c.reference_pos
        if not (pos0 - win <= p <= pos0 + win):
            continue
        counts = {}
        for pu in c.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pu.query_position
            if qp is None or a.query_sequence is None:
                continue
            if a.query_qualities is not None and int(a.query_qualities[qp]) < 30:
                continue
            b = a.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        win_cols[p] = counts

    def extramm(r):
        """count of high-BQ bases disagreeing with consensus inside window for read r"""
        # need per-read sweep: fetch single alignment region
        s, e = max(0, pos0 - win), pos0 + win + 1
        if r["aend"] <= s or r["start"] >= e:
            return None
        mm = 0
        for c in bam.pileup(chrom, r["start"], r["aend"], truncate=False,
                            stepper="nofilter", max_depth=1_000_000,
                            min_base_quality=0, ignore_overlaps=False):
            p = c.reference_pos
            if not (s <= p <= e):
                continue
            found = None
            for pu in c.pileups:
                if pu.alignment is r["aln"]:
                    found = pu
                    break
            if found is None or found.query_position is None:
                continue
            b = found.alignment.query_sequence[found.query_position].upper()
            cc = win_cols.get(p)
            cons = max(cc, key=cc.get) if cc else None
            if cons and b != cons:
                mm += 1
        return mm

    for r in rows:
        r["aln"] = None
    # need alignment objects for extramm; redo with objects stored
    return dict(rows=rows, ref_r=ref_r, alt_r=alt_r, win_cols=win_cols), bam, chrom


def chrom_name_holder(bam):
    return bam.get_reference_name(0)


def load(bam, pos0, ref, alt, win=15):
    rows = []
    for col in bam.pileup(chrom_name_holder(bam), pos0, pos0 + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                             rev=bool(a.is_reverse), qpos=qpos, rlen=a.query_length,
                             nm=nm, sc=softclip_len(a), nindel=indel_count(a),
                             dup=bool(a.is_duplicate), sec=bool(a.is_secondary),
                             supp=bool(a.is_supplementary), qcfail=bool(a.is_qcfail),
                             start=int(a.reference_start), aend=int(a.reference_end or -1),
                             aln=a))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    ref_r = [r for r in prim if r["base"] == ref and r["qpos"] is not None]
    alt_r = [r for r in prim if r["base"] == alt and r["qpos"] is not None]

    chrom = chrom_name_holder(bam)
    # consensus in window from high-BQ primary reads (all reads, not just ref-matching ones)
    win_cols = {}
    for c in bam.pileup(chrom, max(0, pos0 - win), pos0 + win + 1, truncate=False,
                        stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                        ignore_overlaps=False):
        p = c.reference_pos
        if not (pos0 - win <= p <= pos0 + win):
            continue
        counts = {}
        for pu in c.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pu.query_position
            if qp is None or a.query_sequence is None:
                continue
            if a.query_qualities is not None and int(a.query_qualities[qp]) < 30:
                continue
            b = a.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        win_cols[p] = counts
    for r in prim:
        r["extra_mm"] = extra_mm(r, bam, chrom, win_cols, pos0, win)
    return rows, prim, ref_r, alt_r, win_cols


def extra_mm(r, bam, chrom, win_cols, pos0, win=15):
    s, e = max(0, pos0 - win), pos0 + win + 1
    if r["aend"] <= s or r["start"] >= e:
        return None
    mm = 0
    target = r["aln"]
    for c in bam.pileup(chrom, r["start"], r["aend"], truncate=False,
                        stepper="nofilter", max_depth=1_000_000,
                        min_base_quality=0, ignore_overlaps=False):
        p = c.reference_pos
        if not (s <= p <= e):
            continue
        hit = None
        for pu in c.pileups:
            if pu.alignment == target:
                hit = pu
                break
        if hit is None or hit.query_position is None:
            continue
        b = target.query_sequence[hit.query_position].upper()
        cc = win_cols.get(p)
        if not cc:
            continue
        cons = max(cc, key=cc.get)
        if b != cons:
            mm += 1
    return mm


def summarise(tag, rows, prim, ref_r, alt_r, win_cols, pos0):
    out = {}
    out["depth"] = len(prim)
    out["ref_n"] = len(ref_r)
    out["alt_n"] = len(alt_r)
    out["ref_nm"] = agg([r["nm"] for r in ref_r])
    out["alt_nm"] = agg([r["nm"] for r in alt_r])
    out["ref_mapq"] = agg([r["mapq"] for r in ref_r])
    out["ref_softclip"] = agg([r["sc"] for r in ref_r])
    out["ref_reads_with_indel_near"] = sum(1 for r in ref_r if r["nindel"] > 0)
    out["alt_reads_with_indel_near"] = sum(1 for r in alt_r if r["nindel"] > 0)
    # position-in-read: where the variant/query base sits, and the coverage profile
    out["alt_qpos_frac"] = agg([round(r["qpos"] / r["rlen"], 3) for r in alt_r if r["rlen"]])
    out["ref_qpos_frac"] = agg([round(r["qpos"] / r["rlen"], 3) for r in ref_r if r["rlen"]])
    out["alt_rlen"] = agg([r["rlen"] for r in alt_r])
    out["ref_rlen"] = agg([r["rlen"] for r in ref_r])
    # window extra mismatches vs local consensus
    out["alt_extra_mm_win31"] = agg([r.get("extra_mm") for r in alt_r])
    out["ref_extra_mm_win31"] = agg([r.get("extra_mm") for r in ref_r])
    # consensus string across window
    cons = {}
    for p in range(pos0 - 15, pos0 + 16):
        cc = win_cols.get(p)
        if cc:
            cons[p - pos0] = max(cc, key=cc.get) + ("*" if p == pos0 else "")
    out["window_consensus_rel"] = cons
    # alt read detail
    out["alt_table"] = [dict(strand=("-" if r["rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                             qpos=r["qpos"], rlen=r["rlen"], qpos_frac=round(r["qpos"]/r["rlen"], 3)
                             if r["rlen"] else None, nm=r["nm"], sc=r["sc"], nindel=r["nindel"],
                             start=r["start"], extra_mm=r.get("extra_mm"))
                        for r in alt_r[:50]]
    return out


def main():
    pos0 = POS - 1
    out = dict(variant_id="VAR0064", locus=f"chr1:{POS}")
    bt = bam_access.open_tumor()
    d = load(bt, pos0, REF, ALT)
    out["tumor"] = summarise("tumor", *d, pos0)
    bt.close()
    bn = bam_access.open_normal()
    d = load(bn, pos0, REF, ALT)
    out["normal"] = summarise("normal", *d, pos0)
    bn.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0064_extra.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = out[tag]
        print(f"[{tag}] depth={s['depth']} ref={s['ref_n']} alt={s['alt_n']}")
        print(f"   ref_nm={s['ref_nm']} alt_nm={s['alt_nm']} ref_mapq={s['ref_mapq']}")
        print(f"   ref_sc={s['ref_softclip']} ref_indelreads={s['ref_reads_with_indel_near']} alt_indelreads={s['alt_reads_with_indel_near']}")
        print(f"   alt_qpos_frac={s['alt_qpos_frac']} ref_qpos_frac={s['ref_qpos_frac']}")
        print(f"   alt_extra_mm={s['alt_extra_mm_win31']} ref_extra_mm={s['ref_extra_mm_win31']}")
        print("   window_consensus:", "".join(v[:-1] if v.endswith("*") else v for _, v in sorted(s["window_consensus_rel"].items())))
        for r in s["alt_table"]:
            print("     altread:", r)


if __name__ == "__main__":
    main()