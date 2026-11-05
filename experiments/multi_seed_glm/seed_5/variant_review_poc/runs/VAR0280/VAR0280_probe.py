#!/usr/bin/env python
"""Custom read-context probe for VAR0280 (chr11:1690549 C>G).

Additions over the shared extractor (run on a private copy of it as well):
  1. full mismatch profile of every alt read: each mismatched base's reference
     position, distance from the read end, base quality - to tell a lone
     sequencing error from widespread misalignment;
  2. mismatch burden of REF reads at the same site (baseline for this locus);
  3. per-read CIGAR indels and mate info for alt reads;
  4. pileup context +-5bp around the site (any nearby ALT/other-base clusters).
"""
import json, statistics as st
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr11", 1690549, "C", "G"
POS0 = POS1 - 1
FLANK = 5


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def mismatch_profile(aln, fasta=None):
    """List mismatches of a primary alignment vs the reference (no indel walks)."""
    seq = aln.query_sequence
    quals = aln.query_qualities
    out = []
    if seq is None:
        return out
    QPOS0 = POS0
    blocks = aln.get_aligned_pairs(with_seq=False)
    have_ref = fasta is not None
    for qp, rp in blocks:
        if qp is None or rp is None:
            continue
        if have_ref and (rp < QPOS0 - FLANK or rp > QPOS0 + FLANK):
            # still record all mismatches; reference unknown outside fetched span
            pass
        rb = fasta.fetch(CHROM, rp, rp + 1).decode() if have_ref else None
        qb = seq[qp].upper()
        if rb is not None:
            if qb != rb.upper():
                out.append(dict(ref_pos=rp + 1, from_end=min(qp, len(seq) - 1 - qp),
                                base=qb, ref_base=rb.upper(),
                                bq=int(quals[qp]) if quals else None,
                                is_alt=(qb == ALT and rp == QPOS0)))
        elif rp == QPOS0:
            out.append(dict(ref_pos=rp + 1, from_end=min(qp, len(seq) - 1 - qp),
                            base=qb, ref_base="?", bq=int(quals[qp]) if quals else None,
                            is_alt=(qb == ALT)))
    return out


def sample_report(bam, fasta=None, tag=""):
    # reference sequence around the site for the context table
    fa = None
    if fasta is not None:
        fa = fasta
    site_refs = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=200, min_base_quality=0,
                          ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                counts["del"] = counts.get("del", 0) + 1
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        site_refs.append(dict(pos=col.reference_pos + 1, **{k: v for k, v in sorted(counts.items())}))

    # alt reads at the site, with their full mismatch profile
    alt_rows, ref_rows = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            prof = mismatch_profile(aln, fa)
            indels = [(op, l) for op, l in (aln.cigartuples or []) if op in (1, 2)]
            row = dict(sample=tag, base=b, strand="-" if aln.is_reverse else "+",
                       mapq=int(aln.mapping_quality),
                       read_len=aln.query_length,
                       ref_start=int(aln.reference_start),
                       ref_end=int(aln.reference_end),
                       mismatches=[m for m in prof if m["ref_pos"] != POS1 or m["base"] != REF] if b == ALT else prof,
                       indels=indels)
            (alt_rows if b == ALT else ref_rows if b == REF else []).append(row) if False else None
            if b == ALT:
                alt_rows.append(row)
            elif b == REF:
                ref_rows.append(row)
    return alt_rows, ref_rows, site_refs


def main():
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0280/probe_output.json"
    fasta = None
    try:  # some bam_access installs expose a reference; optional
        fasta = getattr(bam_access, "open_reference", lambda: None)()
    except Exception:
        fasta = None
    report = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        alt_rows, ref_rows, ctx = sample_report(bam, fasta, tag)
        bam.close()
        alt_mm = [len(r["mismatches"]) for r in alt_rows]
        ref_mm = [len(r["mismatches"]) for r in ref_rows]
        report[tag] = dict(
            alt_reads=alt_rows,
            ref_reads_sample=ref_rows[:8],
            alt_other_mismatch_counts=dict(n=len(alt_mm), mean=round(st.mean(alt_mm), 2) if alt_mm else None,
                                           median=st.median(alt_mm) if alt_mm else None,
                                           max=max(alt_mm) if alt_mm else None),
            ref_other_mismatch_counts=dict(n=len(ref_mm), mean=round(st.mean(ref_mm), 2) if ref_mm else None,
                                           median=st.median(ref_mm) if ref_mm else None,
                                           max=max(ref_mm) if ref_mm else None),
            pileup_context=ctx,
        )
    if fasta is not None:
        try:
            fasta.close()
        except Exception:
            pass
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"# wrote {out_path}")
    for tag in ("tumor", "normal"):
        r = report[tag]
        print(f"{tag.upper()}: alt reads={len(r['alt_reads'])} alt_other_mismatch mean/med/max="
              f"{r['alt_other_mismatch_counts']['mean']}/{r['alt_other_mismatch_counts']['median']}/{r['alt_other_mismatch_counts']['max']}"
              f" | ref mismatch mean/med/max={r['ref_other_mismatch_counts']['mean']}/{r['ref_other_mismatch_counts']['median']}/{r['ref_other_mismatch_counts']['max']}")
        for row in r["alt_reads"]:
            mm = ", ".join(f"{m['ref_pos']}:{m['ref_base']}>{m['base']}(bq{m['bq']},end{m['from_end']},alt={m['is_alt']})" if m['ref_base'] != "?" else f"{m['ref_pos']}:{m['base']}(bq{m['bq']},end{m['from_end']})" for m in row["mismatches"])
            print(f"  {tag} alt {row['strand']} MQ{row['mapq']} len{row['read_len']} start{row['ref_start']}-{row['ref_end']} indels={row['indels']} mismatches: {mm}")


if __name__ == "__main__":
    main()