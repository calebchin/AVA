#!/usr/bin/env python
"""Probe 2: mismatch-position haplotype analysis for VAR0237 chr20:29359345 G>T."""
import json, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
REF, ALT = "G", "T"
bam = bam_access.open_tumor()

ref_fasta = None
try:
    ref_fasta = bam.reference_sequence if hasattr(bam, "reference_sequence") else None
except Exception:
    pass

alt_mismatch_pos = []
ref_mismatch_pos = []
detail = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        b = a.query_sequence[q].upper()
        if b != ALT and b != REF:
            continue
        # mismatch positions across the aligned part of the read
        mm = []
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            rq = a.query_sequence[qp].upper()
            if rq != "N":
                # reference base unknown without fasta; treat M-block positions via match/mismatch of read to... we need reference
                pass
        # use get_reference_sequence if available via aligned pairs + reference
        for pair in a.get_aligned_pairs(matches_only=True):
            qp, rp = pair
            rb = None
            try:
                rb = bam.get_reference_sequence and None
            except Exception:
                rb = None
        # fallback: use NM tags only per-read position info unavailable without fasta
        # Instead: compare the read to other reads (consensus approach)
        detail.append(dict(name=a.query_name, base=b, mapq=int(a.mapping_quality),
                           is_rev=a.is_reverse, start=int(a.reference_start),
                           end=int(a.reference_end), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None)))
bam.close()

# Consensus approach: build per-position consensus from the ref-base reads across each read's span,
# then list per-alt-read positions where it disagrees with consensus (excluding the variant itself).
bam = bam_access.open_tumor()
region = dict()
for col in bam.pileup(CHROM, POS0 - 130, POS0 + 130, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    cnt = collections.Counter()
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        bq = a.query_qualities[q] if a.query_qualities is not None else 0
        if bq >= 20 and not a.is_reverse:
            cnt[a.query_sequence[q].upper()] += 1
        elif bq >= 20 and a.is_reverse:
            cnt[a.query_sequence[q].upper()] += 1
    region[p] = cnt
bam.close()
consensus = {p: c.most_common(1)[0][0] for p, c in region.items() if c}

def read_mismatch_list(a, consensus):
    mm = []
    for pair in a.get_aligned_pairs(matches_only=True):
        qp, rp = pair
        if qp >= 100000:
            continue
        rq = a.query_sequence[qp].upper()
        cb = consensus.get(rp)
        if cb and rq != cb:
            mm.append(rp - POS0)
    return mm

bam = bam_access.open_tumor()
alt_mm, ref_mm = [], []
rows = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        b = a.query_sequence[q].upper()
        mm = read_mismatch_list(a, consensus)
        rec = dict(base=b, mapq=int(a.mapping_quality), rev=a.is_reverse,
                   start=int(a.reference_start), end=int(a.reference_end),
                   nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                   mm_rel=sorted(mm))
        rows.append(rec)
        (alt_mm if b == ALT else ref_mm).extend(mm)
bam.close()
alts = [r for r in rows if r["base"] == ALT]
refs = [r for r in rows if r["base"] == REF]
out = dict(
    alt_reads=[{k: r[k] for k in ("mapq", "rev", "start", "end", "nm", "mm_rel")} for r in alts],
    alt_mm_all=sorted(alt_mm), ref_mm_all=sorted(ref_mm),
    ref_n=len(refs),
    ref_reads_with_mm=sum(1 for r in refs if r["mm_rel"]),
    alt_reads_with_mm=sum(1 for r in alts if r["mm_rel"]),
    ref_reads=[{k: r[k] for k in ("mapq", "rev", "start", "end", "nm", "mm_rel")} for r in refs],
)
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe2_out.json", "w") as fh:
    json.dump(out, fh, indent=1)