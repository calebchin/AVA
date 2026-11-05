#!/usr/bin/env python
"""VAR0124 custom deep-dive (copy of shared extractor + extra derived features).

Modifications vs shared script (all local to this file, my own copy):
  * per-read detail table for ALL reads at the site (name, strand, MQ, BQ, NM,
    softclip, start/end coords, query pos fraction along read, read length)
  * ref-read NM distribution in tumor (baseline for comparing alt NM)
  * alt vs ref normalized query-position (variant position along the read)
  * raw base counts incl. low-BQ alt observations in the NORMAL at 0 BQ floor
  * 10bp local pileup context (bases at +/-1..10) to spot clustered/misalign
    signatures or neighboring variant signal
"""
import json, sys, os, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr8", 73953148, "T", "A"
POS0 = POS1 - 1


def collect(bam, chrom, pos0):
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = frac = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
                frac = round(qpos / (qlen - 1), 3) if qlen > 1 else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            cig = ""
            if aln.cigartuples:
                cig = "".join(f"{l}{op}" for op, l in aln.cigartuples)
            rows.append(dict(
                name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), read1=aln.is_read1, read2=aln.is_read2,
                nm=nm, softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                start=int(aln.reference_start), end=int(aln.reference_end) if aln.reference_end else None,
                qlen=aln.query_length, qpos=qpos, end_dist=end_dist, frac=frac,
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                qcfail=bool(aln.is_qcfail), mate_start=int(aln.next_reference_start),
                cig=cig))
    return rows


def base_profile(bam, chrom, pos0):
    counts = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            counts.setdefault(b, []).append(bq)
    return {b: dict(n=len(v), bqs=sorted(v)) for b, v in counts.items()}


def local_context(bam, chrom, pos0, radius=10):
    """per-position base counts around the locus (primary, any BQ)."""
    out = {}
    for p in range(pos0 - radius, pos0 + radius + 1):
        if p == pos0:
            continue
        c = {}
        try:
            for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_00, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != p:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if pr.query_position is None or aln.query_sequence is None:
                        continue
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                        continue
                    b = aln.query_sequence[pr.query_position].upper()
                    c[b] = c.get(b, 0) + 1
        except Exception as e:
            out[p + 1] = dict(err=str(e))
            continue
        out[p + 1] = c
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = dict(variant_id="VAR0124", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    for tag, bam in (("tumor", bt), ("normal", bn)):
        rows = collect(bam, CHROM, POS0)
        prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"]) and r["base"]]
        ref_r = [r for r in prim if r["base"] == REF]
        alt_r = [r for r in prim if r["base"] == ALT]
        ref_nm = sorted(r["nm"] for r in ref_r if r["nm"] is not None)
        rep[tag] = dict(
            n_reads=len(rows),
            full_read_table=rows,
            ref_nm_dist=dict(n=len(ref_nm), counts={v: ref_nm.count(v) for v in sorted(set(ref_nm))},
                             median=(st.median(ref_nm) if ref_nm else None),
                             mean=(round(st.mean(ref_nm), 2) if ref_nm else None)),
            alt_detail=[r for r in rows if r["base"] == ALT and not (r["sec"] or r["supp"])],
            raw_bases=base_profile(bam, CHROM, POS0),
            local_context=local_context(bam, CHROM, POS0),
        )
    bt.close(); bn.close()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    with open(out, "w") as fh:
        json.dump(rep, fh, indent=2)
    # stdout summary
    for tag in ("tumor", "normal"):
        d = rep[tag]
        print(f"== {tag} ==  reads={d['n_reads']} refNM={d['ref_nm_dist']}")
        print(" raw base counts:", {b: v['n'] for b, v in d['raw_bases'].items()})
        for b, v in d['raw_bases'].items():
            print(f"   {b}: n={v['n']} bqs={v['bqs']}")
        print(" alt reads detail:")
        for r in d['alt_detail']:
            print("  ", json.dumps(r))
        print(" local context:", json.dumps(d["local_context"]))


if __name__ == "__main__":
    main()