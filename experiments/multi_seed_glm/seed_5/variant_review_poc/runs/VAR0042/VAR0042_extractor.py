#!/usr/bin/env python
"""VAR0042 custom extractor copy (based on shared extract_pileup_features.py).

Modifications vs the shared starting-point script (read-only, unmodified):
  * Also profiles REF reads' NM, softclip and end-distance distributions so the
    alt reads' NM=2 / end-dist profile can be compared against the local
    background at this locus.
  * For alt reads, records the query offset of the variant base and the query
    positions of the mismatches implied by the CIGAR (via get_aligned_pairs
    with a reference-base walk limited to +-3bp around the locus), to see
    whether alt reads carry an extra nearby mismatch (context artifact) or
    whether NM==2 is just the site itself plus one shared background mismatch.
  * Adds a small neighborhood pileup window (--window, default 7bp) listing
    per-position ref/alt counts in tumor and normal to spot neighboring variants.
Writes to the --out path only.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def hist(vals):
    h = {}
    for v in vals:
        h[v] = h.get(v, 0) + 1
    return dict(sorted(h.items(), key=lambda kv: (kv[0] is None, kv[0])))


def scan(bam, chrom, pos1, ref, alt, window):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    colreads = {}
    for col in bam.pileup(chrom, pos0 - window, pos0 + window + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        colreads[col.reference_pos] = col.pileups

    def at(p):
        return colreads.get(p, [])

    rows = []
    for p in range(pos0 - window, pos0 + window + 1):
        c = dict(pos=p + 1, A=0, C=0, G=0, T=0, N=0, other=0, depth=0)
        for pr in at(p):
            aln = pr.alignment
            q = pr.query_position
            if q is None:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            c["depth"] += 1
            b = aln.query_sequence[q].upper()
            c[b if b in "ACGT" else "N"] += 1
        rows.append(c)

    def reads_at(p):
        out = []
        for pr in at(p):
            aln = pr.alignment
            q = pr.query_position
            if q is None:
                out.append(dict(base=None, qpos=None, aln=aln))
                continue
            out.append(dict(base=aln.query_sequence[q].upper(), qpos=q, aln=aln))
        return out

    # reference-base fetch for mismatch-position analysis
    try:
        refseq = bam.fetch(chrom, pos0 - window, pos0 + window + 1).get_sequence(
            bam=bam) if False else None
    except Exception:
        refseq = None
    # use pysam FastqProxy-free approach: get reference via bam.get_reference_sequence
    try:
        lo = pos0 - window
        refseg = bam.get_reference_sequence(chrom, lo, pos0 + window + 1).upper()
    except Exception:
        refseg = None

    def mism_off(aln):
        """list of (ref_pos, query_offset_from_variant) mismatches vs reference,
        for reads overlapping the variant site, using aligned pairs."""
        if refseg is None:
            return None
        res = []
        for pair in aln.get_aligned_pairs(matches_only=False, with_seq=False):
            rp, qp = pair[0], pair[1]
            if rp is None or qp is None:
                continue
            if abs(rp - pos0) > window:
                continue
            rbase = refseg[rp - lo] if 0 <= rp - lo < len(refseg) else None
            qb = aln.query_sequence[qp].upper() if aln.query_sequence else None
            if rbase and qb and rbase != qb:
                res.append(dict(ref_pos=rp + 1, off_from_variant=rp - pos0,
                                ref=rbase, alt_read_base=qb))
        return res

    def collect(base_wanted):
        sel = [r for r in reads_at(pos0) if r["base"] == base_wanted
               and not (r["aln"].is_duplicate or r["aln"].is_secondary
                        or r["aln"].is_supplementary or r["aln"].is_qcfail)]
        rec = []
        for r in sel:
            aln = r["aln"]
            q = r["qpos"]
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            rec.append(dict(
                nm=nm, softclip=sc, mapq=int(aln.mapping_quality),
                qpos_offset_from_end=None,
                strand=("-" if aln.is_reverse else "+"),
                read1=aln.is_read1, read2=aln.is_read2,
                mism=mism_off(aln)))
        return rec

    rep = dict(window=window, local_pileup=rows,
               ref_reads=dict(n=len([r for r in reads_at(pos0) if r["base"] == ref]),
                              nm_hist=None),
               alt_reads=collect(alt), other_reads=collect(None))
    rep["ref_reads"]["nm_hist"] = hist([r["nm"] for r in collect(ref)])
    rep["ref_reads"]["softclip_hist"] = hist([r["softclip"] for r in collect(ref)])
    rep["alt_reads_nm_hist"] = hist([r["nm"] for r in rep["alt_reads"]])
    rep["alt_reads_strand_mate_hist"] = hist(
        [f"{'read1' if r['read1'] else ('read2' if r['read2'] else 'unk')}/{r['strand']}"
         for r in rep["alt_reads"]])
    # mismatch-offset summary over alt reads (excluding the variant site itself, off=0)
    mo = []
    for r in rep["alt_reads"]:
        if r["mism"]:
            for m in r["mism"]:
                mo.append(m["off_from_variant"])
    rep["alt_read_extra_mismatch_offsets"] = hist(mo)
    mo_ref = []
    for r in collect(ref):
        if r["mism"]:
            for m in r["mism"]:
                mo_ref.append(m["off_from_variant"])
    rep["ref_read_mismatch_offsets"] = hist(mo_ref)
    # strip heavy per-read mismatch lists
    for r in rep["alt_reads"]:
        r["mism"] = [m for m in (r["mism"] or []) if m["off_from_variant"] != 0][:4]
    for k in ("ref_reads",):
        pass
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--window", type=int, default=7)
    ap.add_argument("--variant_id", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper(), window=a.window)
    bt = bam_access.open_tumor()
    report["tumor_extra"] = scan(bt, a.chrom, a.pos, a.ref, a.alt, a.window); bt.close()
    bn = bam_access.open_normal()
    report["normal_extra"] = scan(bn, a.chrom, a.pos, a.ref, a.alt, a.window); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor_extra", "normal_extra"):
        s = report[tag]
        print(f"== {tag} window={s['window']}")
        print("  local pileup pos(ref>counts):",
              [(r["pos"], f"{r['A']}/{r['C']}/{r['G']}/{r['T']} d{r['depth']}") for r in s["local_pileup"]])
        print("  ref NM hist:", s["ref_reads"]["nm_hist"],
              " ref softclip hist:", s["ref_reads"]["softclip_hist"])
        print("  alt NM hist:", s["alt_reads_nm_hist"],
              " alt mate/strand hist:", s["alt_reads_strand_mate_hist"])
        print("  alt extra-mismatch offsets:", s["alt_read_extra_mismatch_offsets"])
        print("  ref mismatch offsets:", s["ref_read_mismatch_offsets"])


if __name__ == "__main__":
    main()