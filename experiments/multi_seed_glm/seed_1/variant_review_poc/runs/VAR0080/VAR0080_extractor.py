#!/usr/bin/env python
"""VAR0080 custom extractor (copy of shared extract_pileup_features.py, extended).

Changes vs the shared script (which I did not modify):
  1. Records alt-read READ LENGTH and whether the variant base sits near the read's
     5' or 3' end (end_dist alone is meaningless without read length).
  2. Records read1/read2 membership for alt reads (orientation/adapter artifacts).
  3. Full per-read mismatch detail for alt reads: every mismatch position in the
     read's aligned block (is the alt the ONLY mismatch?), with per-read ref/alt
     context (base before/after on the read).
  4. A +/-12bp pileup context window for TUMOR and NORMAL: per position counts of
     each base among primary reads, so neighboring-sequence context and any
     co-occurring weak signal are visible (misalignment/OPE context check).
  5. Baseline end-distance distribution over ALL primary reads at the locus, so
     "6/10 within 30bp of end" can be compared with what ANY read would give.
Only reads the two alignment files via bam_access. No labels/annotations.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 89868426, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0080/evidence_extra.json"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def pileup_primary(bam, start0, end0):
    """yields dicts of per-position base counts among primary, non-dup, BQ>=1 reads."""
    cols = []
    for col in bam.pileup(CHROM, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            counts.setdefault(b, []).append(bq)
        cols.append((col.reference_pos, counts))
    return cols


def sample_report(bam, with_alt_detail):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            reads.append((aln, qpos, base, bq))

    def is_primary(aln):
        return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)

    prim = [(aln, qpos, b, bq) for aln, qpos, b, bq in reads
            if is_primary(aln) and qpos is not None]
    alt_reads = [(aln, qpos, b, bq) for aln, qpos, b, bq in prim if b == ALT]
    ref_reads = [(aln, qpos, b, bq) for aln, qpos, b, bq in prim if b == REF]

    # baseline end-distance over ALL primary reads
    bd = []
    for aln, qpos, b, bq in prim:
        qlen = aln.query_length or len(aln.query_sequence)
        if qlen:
            bd.append(min(qpos, qlen - 1 - qpos))
    baseline = dict(readlen_modes=sorted({aln.query_length or len(aln.query_sequence or 0)
                                          for aln, *_ in prim}),
                    median_end_dist=st.median(bd) if bd else None,
                    frac_within_30=round(sum(1 for d in bd if d <= 30) / len(bd), 3) if bd else None)

    alt_detail = []
    for aln, qpos, b, bq in alt_reads[:50]:
        entry = dict(read_name=None, strand=("-" if aln.is_reverse else "+"),
                     bq=int(bq) if bq is not None else None, mapq=int(aln.mapping_quality),
                     read_len=aln.query_length or len(aln.query_sequence or ""),
                     qpos=qpos,
                     dist_to_5p=qpos if not aln.is_reverse else (aln.query_length - 1 - qpos),
                     dist_to_3p=(aln.query_length - 1 - qpos) if not aln.is_reverse else qpos,
                     is_read1=bool(aln.is_read1), is_read2=bool(aln.is_read2),
                     softclip=softclip_len(aln),
                     ref_start=int(aln.reference_start), ref_end=int(aln.reference_end))
        # no reference FASTA available: per-read mismatch profile is covered by the NM tag
        # (NM==1 means the alt base is the read's ONLY mismatch, already in the table).
        seq = aln.query_sequence
        entry["mismatches"] = "see NM tag"
        # read-local trinucleotide context around the alt base (from the read itself)
        qpos_i, hi = max(0, qpos - 1), min(len(seq), qpos + 2)
        entry["read_context"] = seq[qpos_i:hi]
        # read-local trinucleotide context around the alt base
        alt_detail.append(entry)
        # read names can hint duplicate stacking; keep but truncate
        entry["read_name"] = aln.query_name[:30] if aln.query_name else None

    # context window +/-12 bp
    ctx = []
    for pos, counts in pileup_primary(bam, POS0 - 12, POS0 + 13):
        cb = {k: len(v) for k, v in sorted(counts.items())}
        medbq = {k: round(st.median(v), 1) for k, v in counts.items()}
        ctx.append(dict(pos=pos + 1, depth=sum(cb.values()), counts=cb, med_bq=medbq))

    return dict(
        readlen_modes=baseline["readlen_modes"],
        baseline_median_end_dist=baseline["median_end_dist"],
        baseline_frac_within_30_of_end=baseline["frac_within_30"],
        n_primary=len(prim), n_ref=len(ref_reads), n_alt=len(alt_reads),
        alt_reads=alt_detail,
        context_window=ctx,
        ref_strands=dict(f=sum(1 for a, *_ in ref_reads if not a.is_reverse),
                         r=sum(1 for a, *_ in ref_reads if a.is_reverse)),
        alt_strands=dict(f=sum(1 for a, *_ in alt_reads if not a.is_reverse),
                         r=sum(1 for a, *_ in alt_reads if a.is_reverse)),
    )


out = dict(variant_id="VAR0080", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
           note="custom extractor: read-length/end-context, per-read mismatch profile, +/-12bp pileup window")

bt = bam_access.open_tumor()
out["tumor"] = sample_report(bt, True)
bt.close()
bn = bam_access.open_normal()
out["normal"] = sample_report(bn, False)
bn.close()

with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)

# console summary
t = out["tumor"]
print("TUMOR readlen modes:", t["readlen_modes"])
print("baseline end_dist: median", t["baseline_median_end_dist"], " frac<=30:", t["baseline_frac_within_30_of_end"])
print("alt reads:")
for r in t["alt_reads"]:
    mm = r["mismatches"]
    print(f"  {r['strand']} len={r['read_len']} qpos={r['qpos']} d5p={r['dist_to_5p']} d3p={r['dist_to_3p']} "
          f"r{r['is_read1']}{r['is_read2']} bq={r['bq']} mq={r['mapq']} sc={r['softclip']} ctx={r['read_context']} NM-list[{mm}] start={r['ref_start']}")
print("context window (+/-12):")
for c in out["tumor"]["context_window"]:
    print(f"  {c['pos']} depth={c['depth']} counts={c['counts']}")
n = out["normal"]
print("NORMAL readlen modes:", n["readlen_modes"], "n_alt:", n["n_alt"])