#!/usr/bin/env python
"""Custom deep-dive for VAR0177 chr22:16031389 G>A.

Modifications vs the shared extract_pileup_features.py:
  - per-read comparison of ALT vs REF reads on the same axes (MAPQ, BQ, NM,
    distance to nearest read end, variant position fraction along the read)
  - mismatch count within a +/-30bp window around the locus per read,
    excluding the variant base itself (local misalignment context)
  - NM histogram of ref reads vs alt reads
  - MAPQ-strata breakdown of ref vs alt (would expose a low-MQ-only artifact)
  - distinct qnames among alt reads (fragment-level collapse)
Runs for tumor and normal.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr22", 16031389, "G", "A"
POS0 = POS - 1
WINDOW = 30


def med(v):
    if not v:
        return None
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


def summarize(opener, sample):
    bam = opener()
    # No reference FASTA available here; build a per-column consensus over the
    # window from all primary reads (BQ>15) and count matches against that --
    # an honest proxy for reference mismatches in the LOCAL window.
    region_reads = []
    for r in bam.fetch(CHROM, POS0 - WINDOW, POS0 + WINDOW + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.query_sequence is None or r.query_qualities is None:
            continue
        region_reads.append(r)
    cols = collections.defaultdict(collections.Counter)
    for r in region_reads:
        for qi, ri in enumerate(r.get_reference_positions(full_length=True)):
            if ri is None:
                continue
            b = r.query_sequence[qi].upper()
            q = r.query_qualities[qi]
            if q > 15 and b in "ACGT":
                cols[ri][b] += 1
    consensus = {ri: c.most_common(1)[0][0] for ri, c in cols.items()}

    rows = []
    for r in region_reads:
        seq = r.query_sequence
        qual = r.query_qualities
        apos = r.get_reference_positions(full_length=True)
        if POS0 not in apos:
            continue
        qpos = apos.index(POS0)
        base = seq[qpos].upper()
        bq = qual[qpos]
        d_end = min(qpos, len(seq) - 1 - qpos)
        # local-window mismatches vs consensus, excluding the variant base itself
        nm_local = 0
        fwd_seq = seq if not r.is_reverse else r.get_forward_sequence().upper()
        for qi, ri in enumerate(apos):
            if ri is None or ri == POS0 or abs(ri - POS0) > WINDOW:
                continue
            cb = consensus.get(ri)
            if cb and qi < len(fwd_seq) and fwd_seq[qi] != cb and qual[qi] > 15:
                nm_local += 1
        rows.append(dict(base=base, bq=bq, mq=r.mapping_quality,
                         strand="-" if r.is_reverse else "+", d_end=d_end,
                         read_len=len(seq), qname=r.qname,
                         nm=r.get_tag("NM") if r.has_tag("NM") else None,
                         nm_local=nm_local))
    pass  # closes after both summarize loops run via region_reads reuse

    ref = [x for x in rows if x["base"] == REF]
    alt = [x for x in rows if x["base"] == ALT]
    other = [x for x in rows if x["base"] not in (REF, ALT)]

    def block(rs):
        return dict(
            n=len(rs),
            mq_sorted=sorted(x["mq"] for x in rs),
            mq_lt20=sum(1 for x in rs if x["mq"] < 20),
            bq_min=min(x["bq"] for x in rs), bq_med=med([x["bq"] for x in rs]),
            nm_hist=dict(sorted(collections.Counter(x["nm"] for x in rs).items())),
            nm_local_med=med([x["nm_local"] for x in rs]),
            nm_local_max=max((x["nm_local"] for x in rs), default=None),
            d_end_med=med([x["d_end"] for x in rs]),
        )

    out = dict(
        sample=sample, n_primary=len(rows),
        ref=block(ref),
        alt=block(alt) if alt else None,
        alt_detail=dict(
            bq_sorted=sorted(x["bq"] for x in alt),
            d_end_sorted=sorted(x["d_end"] for x in alt),
            strand=dict(collections.Counter(x["strand"] for x in alt)),
            pos_frac_sorted=sorted(round(x["d_end"] / (x["read_len"] / 2.0), 2) for x in alt),
            distinct_qnames=len(set(x["qname"] for x in alt)),
            per_read=[(x["qname"], x["strand"], x["bq"], x["mq"], x["d_end"], x["nm"], x["nm_local"]) for x in alt],
        ) if alt else None,
        other=dict(n=len(other), bases=dict(collections.Counter(x["base"] for x in other))),
        mq_strata=dict(("%s_MQ%s" % (k[1], ">=20" if k[0] else "<20"), v)
                       for k, v in sorted(collections.Counter((x["mq"] >= 20, x["base"]) for x in rows).items())),
    )
    print(json.dumps(out, indent=1))


summarize(open_tumor, "tumor")
summarize(open_normal, "normal")