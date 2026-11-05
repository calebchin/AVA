"""Probe 2 for VAR0274: orientation classes + local mismatch vectors vs consensus."""
import sys, os, json, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr15", 61397584
POS0 = POS - 1
LO, HI = POS0 - 30, POS0 + 30  # 0-based half-open ref span of interest (61bp)

bam = open_tumor()

# 1. consensus over region from all primary reads with BQ>=20
consensus = {}
counts = {p: collections.Counter() for p in range(LO, HI)}
for col in bam.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                      min_base_quality=20, max_depth=1000000, ignore_overlaps=False):
    if LO <= col.reference_pos < HI:
        for pus in col.pileups:
            a = pus.alignment
            if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qp = pus.query_position
            if qp is None or a.query_sequence is None:
                continue
            counts[col.reference_pos][a.query_sequence[qp].upper()] += 1
ref_seq = {}
for p, c in counts.items():
    ref_seq[p] = c.most_common(1)[0][0]

# 2. per-read: bases over [LO,HI), mismatches vs consensus, orientation class
class_ct = collections.Counter()
alt_reads, ref_reads, other_reads = [], [], []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      min_base_quality=0, max_depth=1000000, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pus in col.pileups:
        a = pus.alignment
        if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pus.query_position
        if qp is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qp].upper()
        # map ref span to query positions
        rpos2 = {}
        for rp, cp in a.get_aligned_pairs():
            if rp is not None and cp is not None and LO <= rp < HI:
                rpos2[rp] = cp
        mism = []
        for rp, cp in sorted(rpos2.items()):
            rbase = a.query_sequence[cp].upper()
            if rbase != ref_seq[rp]:
                bqq = int(a.query_qualities[cp])
                mism.append((rp + 1, rbase, ref_seq[rp], bqq))
        cls = ("read1" if a.is_read1 else "read2") + ("F" if not a.is_reverse else "R")
        rec = dict(name=a.query_name, cls=cls, base=base, bq=int(a.query_qualities[qp]),
                   mapq=int(a.mapping_quality), nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                   start=int(a.reference_start), n_mismatch_win=len(mism),
                   mism=[m for m in mism if m[3] > 15][:12], mism_lowq=sum(1 for m in mism if m[3] <= 15))
        class_ct[(cls, "ALT" if base == "T" else "REF/oth")] += 1
        if base == "T":
            alt_reads.append(rec)
        else:
            ref_reads.append(rec)

print("orientation classes (pos-specific reads):")
for k, v in sorted(class_ct.items()):
    print("  ", k, v)
ref_cls = collections.Counter(c for c in ({}))
print()
print("ALT READS: mismatch vectors (ref>15 BQ only; plus count of low-BQ mismatches)")
for r in alt_reads:
    print(" ", r["name"][-8:], r["cls"], "nm=", r["nm"], "mq=", r["mapq"],
          "mm_win=", r["n_mismatch_win"], "lowq_mm=", r["mism_lowq"], r["mism"])
print()
mms = [r["n_mismatch_win"] for r in ref_reads]
import statistics as st
print("REF reads n=", len(ref_reads), "mismatch-window median=", st.median(mms),
      "mean= %.2f" % st.mean(mms), "dist=", collections.Counter(mms))
print("REF read orientation classes:", collections.Counter(r["cls"] for r in ref_reads))
print()
print("consensus 585-587:", ref_seq.get(POS0 + 1), ref_seq.get(POS0 + 2), ref_seq.get(POS0 + 3))