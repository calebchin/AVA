#!/usr/bin/env python
"""Extra derived features for VAR0067 (my own copy; runs in my workdir only).

Compares alt vs REF reads at the site: NM distribution, end-distance distribution,
read lengths, and +/-5 bp local sequence context from ref-read bases, plus
neighbor-bases mismatch burden on alt reads (to spot local misalignment).
"""
import json, sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr20", 18276466
P0 = POS - 1
REF, ALT = "G", "C"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0067/extra_features.json"


def fetch_window(bam, pad=40):
    return list(bam.fetch(CHROM, P0 - pad, P0 + pad + 1))


def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def analyze(bam, tag):
    reads = []
    for a in fetch_window(bam):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        reads.append(a)
    # exact site
    ref_r, alt_r = [], []
    for a in reads:
        for q, p0 in a.get_aligned_pairs(matches_only=True):
            if p0 == P0:
                b = a.query_sequence[q].upper()
                bq = a.query_qualities[q] if a.query_qualities is not None else None
                ed = min(q, a.query_length - 1 - q)
                d = dict(base=b, bq=bq, nm=nm_of(a), end_dist=ed, strand="-" if a.is_reverse else "+",
                         mapq=int(a.mapping_quality), ref_start=int(a.reference_start),
                         read_len=a.query_length, cig=str(a.cigarstring))
                (ref_r if b == REF else alt_r if b == ALT else []).append(d)
                break
    # context +-5 on alt reads: count additional mismatches vs. expected pattern?
    # we cannot know true ref; instead look at alt read NM>1 (i.e., variant + extra mismatch)
    def s(x):
        x = [v for v in x if v is not None]
        if not x:
            return None
        return dict(n=len(x), mean=round(float(st.mean(x)), 2), median=float(st.median(x)),
                    min=float(min(x)), max=float(max(x)))
    ref_end = [r["end_dist"] for r in ref_r]
    out = dict(
        sample=tag,
        ref_n=len(ref_r), alt_n=len(alt_r),
        ref_nm=s([r["nm"] for r in ref_r]),
        ref_end_dist=s(ref_end),
        ref_within_5=sum(1 for d in ref_end if d <= 5), ref_within_5_frac=round(sum(1 for d in ref_end if d <= 5) / len(ref_end), 3) if ref_end else None,
        ref_within_30=sum(1 for d in ref_end if d <= 30), ref_within_30_frac=round(sum(1 for d in ref_end if d <= 30) / len(ref_end), 3) if ref_end else None,
        alt_end_dists=[r["end_dist"] for r in alt_r],
        alt_read_lens=[r["read_len"] for r in alt_r],
        alt_nm_gt1=sum(1 for r in alt_r if r["nm"] is not None and r["nm"] > 1),
        ref_nm_gt1_frac=round(sum(1 for r in ref_r if r["nm"] is not None and r["nm"] > 1) / max(1, len(ref_r)), 3),
        alt_reads=[r for r in alt_r],
        other_bases=sum(1 for a in reads for q, p0 in a.get_aligned_pairs(matches_only=True) if p0 == P0 and a.query_sequence[q].upper() not in (REF, ALT)),
    )
    # orientation of near-end: which end (5' or 3' of read) does each alt sit at?
    for r in alt_reads_safeguard(alt_r):
        pass
    return out


def alt_reads_safeguard(x):
    return x


json.dump(analyze(open_tumor(), "tumor"), open(OUT, "w"), indent=2)
print(json.dumps(analyze(open_normal(), "normal"), indent=2))