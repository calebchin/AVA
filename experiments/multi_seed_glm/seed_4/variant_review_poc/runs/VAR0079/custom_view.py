"""Custom read-level view for VAR0079 chr8:52328800 G>T.
Compares alt reads to ref reads (NM, end distance, BQ), and shows a small
pileup window context around the locus for tumor and normal."""
import sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr8", 52328800, "G", "T"
POS0 = POS1 - 1


def reads(bam):
    for r in bam.fetch(CHROM, POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > POS0 or r.reference_end is None or r.reference_end <= POS0:
            continue
        yield r


def per_read(r):
    bq = bq_at = None
    seq = r.query_sequence
    qual = r.query_qualities
    nm = int(r.get_tag("NM")) if r.has_tag("NM") else None
    # base at locus
    for qp, rp in r.get_aligned_pairs():
        if rp == POS0:
            bq = qual[qp]
            base = seq[qp]
            return base, bq, nm, POS0 - r.reference_start + 1, r.reference_end - 1 - POS0
    return None, None, nm, None, None


for label, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    print("=====", label, "=====")
    ref_nm, ref_enddist, ref_bq = [], [], []
    alt_rows = []
    base_counts = Counter()
    for r in reads(bam):
        base, bq, nm, dstart, dend = per_read(r)
        base_counts[base] += 1
        edist = min(dstart, dend) if dstart is not None else None
        if base == ALT:
            alt_rows.append((r.query_name, "+" if not r.is_reverse else "-", bq, r.mapping_quality,
                             nm, dstart, dend, r.template_length, r.query_length))
        elif base == REF:
            ref_nm.append(nm)
            ref_enddist.append(edist)
            ref_bq.append(bq)
    print("base counts:", dict(base_counts))
    print("ref NM: n=%d med=%s mean=%.2f max=%s; dist<=30: %d/%d" % (
        len(ref_nm), st.median(ref_nm), sum(ref_nm) / len(ref_nm), max(ref_nm),
        sum(1 for d in ref_enddist if d is not None and d <= 30), len(ref_enddist)))
    print("ref BQ: med=%s min=%s" % (st.median(ref_bq), min(ref_bq)))
    print("alt rows: (qname,strand,BQ,MQ,NM,distStart,distEnd,tlen,readlen)")
    for row in alt_rows:
        print("   ", row)
    # window context: mismatches at neighbouring positions for alt reads
    print("-- pileup window +/-3 around locus (tumor only alt-read context) --")