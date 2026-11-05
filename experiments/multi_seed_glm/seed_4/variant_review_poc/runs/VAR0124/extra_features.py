#!/usr/bin/env python
"""Custom extra read-level features for VAR0124 (chr8:73953148 T>A).

Changes vs the shared extractor (this is my own copy/companion):
  1. ref-read NM distribution (to compare alt vs ref mismatch burden).
  2. per-read mismatch composition around the locus (window +/- 60bp): how many
     mismatches each read carries within 20bp of read ends, and on which
     reference base they fall (to detect a strand/end-localized error signature).
  3. QNAME + mate info for alt reads: are the four alt reads independent
     fragments or mates of the same molecule?
  4. reverse-strand-only mismatch burden: count reads whose mismatches are
     concentrated on one strand or at one end pattern.
  5. base composition of ref reads at the same position by strand.
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

BAM = bam_access.open_tumor()
CHROM, POS1, REF, ALT = "chr8", 73953148, "T", "A"
POS0 = POS1 - 1


def nm_tag(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def read_mismatch_positions(aln):
    """reference positions where the read carries a base that differs from ref
    (mismatch per CIGAR MD-free approach: compare query vs reference in a window)."""
    out = []
    try:
        ref_seq = BAM.get_reference_sequence().upper()
    except Exception:
        ref_seq = None
    if ref_seq is None or aln.query_sequence is None:
        return out, None
    pairs = aln.get_aligned_pairs(matches_only=True)
    q = aln.query_sequence.upper()
    for rpos, qpos in pairs:
        if abs(rpos - POS0) > 60:
            continue
        if q[qpos] != ref_seq[rpos]:
            out.append(dict(rpos=rpos + 1, refbase=ref_seq[rpos], readbase=q[qpos],
                            from_q_end=min(qpos, len(q) - 1 - qpos),
                            is_rev=aln.is_reverse))
    return out, aln.get_reference_sequence is not None


alt_reads, ref_reads = [], []
bam_window_reads = []
for col in BAM.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        qlen = aln.query_length or len(aln.query_sequence)
        rec = dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                   bq=bq, mapq=int(aln.mapping_quality), nm=nm_tag(aln),
                   qstart=qpos, from_q_end=min(qpos, qlen - 1 - qpos),
                   tlen=aln.template_length, mate_start=int(aln.reference_start),
                   next_ref_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                   base=base, ref_start=int(aln.reference_start), ref_end=int(aln.reference_end))
        mm, _ = read_mismatch_positions(aln)
        rec["mismatches_window60"] = mm
        bam_window_reads.append(rec)
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_reads.append(rec)

report = {}

ref_nm = [r["nm"] for r in ref_reads if r["nm"] is not None]
alt_nm = [r["nm"] for r in alt_reads if r["nm"] is not None]
report["nm_ref"] = dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                        median=st.median(ref_nm) if ref_nm else None,
                        min=min(ref_nm) if ref_nm else None, max=max(ref_nm) if ref_nm else None)
report["nm_alt"] = dict(n=len(alt_nm), mean=round(st.mean(alt_nm), 2) if alt_nm else None,
                        median=st.median(alt_nm) if alt_nm else None,
                        min=min(alt_nm) if alt_nm else None, max=max(alt_nm) if alt_nm else None)
report["ref_nm_ge5"] = sum(1 for v in ref_nm if v >= 5)

# mate identity of alt reads
report["alt_reads_detail"] = [
    dict(qname=r["qname"], strand=r["strand"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
         ref_start=r["ref_start"], ref_end=r["ref_end"], mate_start=r["next_ref_start"],
         tlen=r["tlen"], from_q_end=r["from_q_end"],
         n_mm_win60=len(r["mismatches_window60"]),
         mismatches=r["mismatches_window60"])
    for r in alt_reads]

# same qname => same fragment (pair); shared start different qname => optical/dup-ish
starts_alt = Counter(r["ref_start"] for r in alt_reads)
qnames_alt = Counter(r["qname"] for r in alt_reads)
report["alt_start_hist"] = {str(k): v for k, v in sorted(starts_alt.items())}
report["alt_qname_mult"] = {k: v for k, v in qnames_alt.items() if v > 1}

# ref reads: any reverse-strand reads sharing alt reads' fragment starts (context)
alt_start_set = set(starts_alt)
report["ref_reads_sharing_alt_starts"] = sum(1 for r in ref_reads if r["ref_start"] in alt_start_set)

# strand breakdown + mean NM by strand for all reads at site
by_strand = {}
for r in bam_window_reads:
    s = by_strand.setdefault(r["strand"], dict(n=0, bases=Counter(), nm=[]))
    s["n"] += 1
    s["bases"][r["base"]] += 1
    if r["nm"] is not None:
        s["nm"].append(r["nm"])
report["site_by_strand"] = {s: dict(n=d["n"], bases={k: v for k, v in d["bases"].items()},
                                    nm_mean=round(st.mean(d["nm"]), 2) if d["nm"] else None)
                            for s, d in by_strand.items()}

# mismatch profile: total mismatches in window by read group, and where they sit
def mm_profile(rs):
    tot = 0; near_end = 0; by_ref = Counter(); by_readbase = Counter(); per = []
    for r in rs:
        mms = r["mismatches_window60"]
        per.append((r["qname"], len(mms)))
        for m in mms:
            tot += 1
            if m["from_q_end"] <= 20:
                near_end += 1
            by_ref[m["refbase"]] += 1
            by_readbase[m["readbase"]] += 1
    return dict(total=tot, near_end_le20=near_end, per_mm_per_read=per,
                refbases={k: v for k, v in by_ref.items()},
                readbases={k: v for k, v in by_readbase.items()})

report["mm_profile_alt"] = mm_profile(alt_reads)
report["mm_profile_ref"] = mm_profile(ref_reads)

# mismatches at the variant position itself, per read, incl. from-end distances
report["alt_reads_mm_distances"] = [
    dict(qname=r["qname"], from_q_end=r["from_q_end"], n_mm=len(r["mismatches_window60"]),
         mm_dists=[m["from_q_end"] for m in r["mismatches_window60"]])
    for r in alt_reads]

# reference context +/- 10bp around the position
try:
    refseq = BAM.get_reference_sequence()
    fa = BAM.fetch(CHROM, POS0 - 12, POS0 + 12).upper() if hasattr(BAM, "fetch") else None
    report["ref_context_24"] = fa
except Exception as e:
    report["ref_context_24"] = f"err:{e}"

print(json.dumps(report, indent=1))