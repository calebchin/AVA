#!/usr/bin/env python
"""Custom deep-dive for VAR0101 chr2:241193889 C>T.

Derived from the shared extractor (not modified). Adds:
  - per-alt-read full mismatch profile vs ref (which other positions differ)
  - read cycle position (qpos), mate strand/coords, insert size
  - window context: neighboring low-level mismatching bases in tumor/normal
  - per-ref-read mismatch distribution for comparison
  - orientation of alt reads (is_reverse vs mate) and q0 end
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 241193889, "C", "T"
POS0 = POS1 - 1
WIN = 60  # bp context window each side


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            r = dict(
                base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse),
                qpos=qpos,
                qlen=aln.query_length or len(aln.query_sequence),
                ref_start=int(aln.reference_start),
                cigar=aln.cigarstring,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                mpos=int(aln.next_reference_start),
                mrev=bool(aln.mate_is_reverse),
                tlen=int(aln.template_length or 0),
                dup=bool(aln.is_duplicate),
                sec=bool(aln.is_secondary or aln.is_supplementary),
                qname=aln.query_name,
                end_dist=min(qpos, (aln.query_length or len(aln.query_sequence)) - 1 - qpos),
                left_clip=aln.cigartuples[0][1] if aln.cigartuples and aln.cigartuples[0][0] == 4 else 0,
                right_clip=aln.cigartuples[-1][1] if aln.cigartuples and aln.cigartuples[-1][0] == 4 else 0,
            )
            r["is_alt"] = (r["base"] == ALT)
            r["end_qpos"] = (qpos <= 30)  # within 30bp of the 5' read end (start side)
            rows.append(r)
    return rows


def mismatch_positions(alts):
    """For each read (pysam alignment spanning POS0), record ref->obs at all bases in
    a window around the locus, to find shared off-target mismatch blocks (misalignment)."""
    out = []
    for aln in alts:
        seq = aln.query_sequence
        qual = aln.query_qualities
        refseq = aln.get_reference_sequence()
        pairs = aln.get_aligned_pairs(matches_only=True)
        mm = []
        for rp, qp in pairs:
            if abs(rp - POS0) > WIN:
                continue
            if refseq is None:
                continue
            refb = refseq[rp - aln.reference_start].upper()
            obs = seq[qp].upper()
            if obs != refb and obs not in "N":
                mm.append(dict(rp=rp, ref=refb, obs=obs, bq=(int(qual[qp]) if qual else None),
                               qpos=qp, d_end=min(qp, aln.query_length - 1 - qp)))
        out.append(dict(qname=aln.query_name, rev=bool(aln.is_reverse),
                        mapq=int(aln.mapping_quality), nm=mm, read_pos0=int(aln.reference_start)))
    return out


def fetch_primary(bam):
    return [a for a in bam.fetch(CHROM, POS0, POS0 + 1)
            if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]


def summarize(name, rows):
    prim = [r for r in rows if not r["sec"]]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    print(f"\n===== {name} =====")
    print(f"primary={len(prim)} ref={len(ref)} alt={len(alt)}")
    for r in alt:
        frac_start = (r["qpos"]) / r["qlen"] if r["qlen"] else None
        print(f"  ALT {r['qname']} base={r['base']} BQ={r['bq']} MQ={r['mapq']} rev={r['rev']} "
              f"qpos={r['qpos']}/{r['qlen']} (frac {frac_start:.2f}) end_dist={r['end_dist']} "
              f"NM={r['nm']} clip={r['left_clip']}/{r['right_clip']} start={r['ref_start']} "
              f"mstart={r['mpos']} tlen={r['tlen']} dup={r['dup']}")
    refnm = [r["nm"] for r in ref if r["nm"] is not None]
    refqd = [r["end_dist"] for r in ref]
    print(f"  ref read NM: med={st.median(refnm) if refnm else None} "
          f"mean={round(st.mean(refnm),2) if refnm else None} min={min(refnm) if refnm else None} max={max(refnm) if refnm else None}")
    print(f"  ref read end_dist: med={st.median(refqd)} frac<=30: {sum(1 for d in refqd if d<=30)/len(refqd):.2f}")
    return alt


def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
        rows = collect(bam)
        alts = summarize(name, rows)
        # deep mismatch profile on the actual alt reads
        prim_alns = fetch_primary(bam)
        alt_alns = [a for a in prim_alns
                    if not (a.is_secondary or a.is_supplementary or a.is_duplicate)
                    and a.query_sequence is not None
                    and (a.get_forward_sequence and a.get_forward_sequence()[0] is not None)]
        want = {a.query_name for a in prim_alns
                if a.query_sequence is not None
                and [c for c, _ in ((0, 0),)] }  # placeholder no-op
        # simpler: pick alt reads by base at locus
        alt_alns = []
        for a in prim_alns:
            try:
                qp = a.get_reference_positions().index(POS0) if False else None
            except Exception:
                pass
        for a in prim_alns:
            pairs = dict((rp, qp) for rp, qp in a.get_aligned_pairs(matches_only=True) if rp == POS0)
            if not pairs:
                continue
            qp = pairs[POS0]
            if a.query_sequence and qp is not None and a.query_sequence[qp].upper() == ALT:
                alt_alns.append(a)
        ref_alns = []
        for a in prim_alns:
            pairs = dict((rp, qp) for rp, qp in a.get_aligned_pairs(matches_only=True) if rp == POS0)
            if not pairs:
                continue
            qp = pairs[POS0]
            if a.query_sequence and qp is not None and a.query_sequence[qp].upper() == REF:
                ref_alns.append(a)
        prof = mismatch_positions(alt_alns)
        print(f"  --- alt-read mismatch profile (window +/-{WIN}bp) ---")
        for p in prof:
            mms = ",".join(f"{m['ref']}>{m['obs']}@{m['rp'] - POS0:+d}(BQ{m['bq']},dE{m['d_end']})" for m in p["nm"]) or "none"
            print(f"    {p['qname']} rev={p['rev']} MQ={p['mapq']} start={p['read_pos0']}: {mms}")
        # ref-read mismatch rate for baseline (count any MM in window)
        ref_mm_counts = [len(mismatch_positions([a])[0]["nm"]) for a in ref_alns]
        if ref_mm_counts:
            print(f"  --- ref-read window mismatch count: med={st.median(ref_mm_counts)} "
                  f"mean={round(st.mean(ref_mm_counts),2)} max={max(ref_mm_counts)} n0={sum(1 for c in ref_mm_counts if c==0)}/{len(ref_mm_counts)}")
    bt.close(); bn.close()


if __name__ == "__main__":
    main()