#!/usr/bin/env python
"""Custom read-level investigation for VAR0080 chr7:89868426 G>T.
Uses bam_access open_tumor/open_normal. Derives extra features:
 - fragment/pair structure of alt reads (mate start, read1/read2, tlen)
 - per-read base-level mismatches near locus
 - normal base counts
"""
import sys, os, json, collections
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS0, REF, ALT = "chr7", 89868426 - 1, "G", "T"

def aligned_mismatches(aln, pos0):
    mism = []
    try:
        ref_seq = aln.get_reference_sequence()
    except Exception:
        ref_seq = None
    seq = aln.query_sequence
    qs = aln.query_qualities
    if ref_seq is None or seq is None:
        return mism
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None:
            continue
        if rp >= len(ref_seq) or qp >= len(seq):
            continue
        if ref_seq[rp].upper() == "N":
            continue
        if seq[qp].upper() != ref_seq[rp].upper():
            mism.append(dict(rel=rp - pos0, ref_base=ref_seq[rp].upper(),
                             read_base=seq[qp].upper(), bq=int(qs[qp]) if qs else None))
    return mism

def probe(bam, label):
    print(f"==== {label} ====")
    alt_reads, ref_reads, base_counts = [], [], collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            base_counts[base] += 1
            dup = bool(aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail)
            if dup:
                continue
            rec = dict(base=base, bq=int(aln.query_qualities[qpos]), mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), read_pair=2 if aln.is_read2 else 1,
                       name=aln.query_name, tlen=aln.template_length, mate_start=aln.next_reference_start,
                       is_rp=bool(aln.is_read1),
                       end_dist=min(qpos, len(aln.query_sequence) - 1 - qpos),
                       start=int(aln.reference_start))
            if base == ALT:
                rec["mismatches"] = aligned_mismatches(aln, POS0)
                alt_reads.append(rec)
            else:
                rec.pop("mismatches", None)
                ref_reads.append(rec)
    print(f"{label}: raw base counts {dict(base_counts)}  | primary alt={len(alt_reads)} ref={len(ref_reads)}")
    for r in alt_reads:
        print("ALT:", json.dumps(r))
    print(f"{label} alt read1/read2:", dict(collections.Counter(r["read_pair"] for r in alt_reads)))
    print(f"{label} ref read1/read2:", dict(collections.Counter(r["read_pair"] for r in ref_reads)))
    print(f"{label} alt tlen sorted:", sorted(r["tlen"] for r in alt_reads))
    print(f"{label} alt starts:", sorted(r["start"] for r in alt_reads))
    print(f"{label} alt mate starts:", sorted(r["mate_start"] for r in alt_reads))
    return alt_reads

tumor_alt = probe(bam_access.open_tumor(), "TUMOR")
probe(bam_access.open_normal(), "NORMAL")
print("DONE PROBE")