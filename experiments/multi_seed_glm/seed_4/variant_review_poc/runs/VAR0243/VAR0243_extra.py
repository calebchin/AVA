"""Derive extra read-level features for VAR0243 chr20:40726689 C>T.

Custom analysis (my own copy of the extractor logic, simplified):
  1. Is this locus a read-end hotspot? (how many reads in [tumor, normal]
     terminate exactly at / adjacent to the locus, ref vs alt)
  2. Base composition immediately flanking the locus on reads whose
     alignment ends at the locus (hint of local alignment break vs chance).
  3. Position-of-base statistics for alt vs ref reads (raw offsets).
  4. Neighbor-context mismatch burden: for alt reads, where their other
     mismatches fall.
Read-only: uses shared bam_access under the workspace scripts dir.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr20", 40726689  # 1-based, ref C, alt T
REF, ALT = "C", "T"


def summarize(sample_name, fh):
    ends_at_locus = 0
    start_at_minus1 = 0
    fwd = rev = 0
    alt_offsets = []
    ref_offsets = []
    alt_reads = []
    ref_end_breakdown = collections.Counter()
    depth = 0
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        quals = r.query_qualities
        pos0 = POS - 1 - r.reference_start  # 0-based offset of the locus in read
        depth += 1
        if r.is_reverse:
            rev += 1
        else:
            fwd += 1
        if pos0 < 0 or pos0 >= len(seq):
            continue
        base = seq[pos0].upper()
        bq = quals[pos0] if quals is not None else -1
        end_dist = min(pos0, len(seq) - 1 - pos0)
        is_last = (pos0 == len(seq) - 1)
        is_first = (pos0 == 0)
        if is_last:
            ends_at_locus += 1
            ref_end_breakdown[(base, bq)] += 1
        if is_first:
            start_at_minus1 += 1
        info = dict(strand="-" if r.is_reverse else "+", bq=bq, mapq=r.mapping_quality,
                    readlen=len(seq), pos0=pos0, end_dist=end_dist, first=is_first,
                    last=is_last, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                    start=r.reference_start, cigar=r.cigarstring)
        if base == ALT:
            alt_offsets.append(end_dist)
            alt_reads.append(info)
        elif base == REF:
            ref_offsets.append(end_dist)
    return dict(sample=sample_name, depth=depth, fwd=fwd, rev=rev,
                ends_at_locus=ends_at_locus,
                last_base_bq_breakdown=[[b, q, n] for (b, q), n in ref_end_breakdown.items()],
                alt_reads=alt_reads)


out = {}
for nm, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    out[nm] = summarize(nm, fh)

print(json.dumps(out, indent=1))