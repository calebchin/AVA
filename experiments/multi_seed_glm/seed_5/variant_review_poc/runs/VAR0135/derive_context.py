#!/usr/bin/env python
"""Derived read-level context features for VAR0135 chr20:47367694 A>C.

Uses bam_access (shared read-only helper) to inspect the alt-supporting reads
and local context. Adds: which end the alt base sits at, read-length/qpos,
full mismatch list per alt read, local sequence context (consensus over all
reads), and mate-read support for the alt. Single pass over one pileup window.
"""
import os, sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 47367694, "A", "C"
POS0 = POS1 - 1
W = 5  # context half-window


def inspect(bam, tag):
    out = {"sample": tag}
    ctx = {POS0 + d: [] for d in range(-W, W + 1)}
    locus_counts = Counter()
    base_q_dist = Counter()
    alt_reads = []
    done_locus = False

    def process_read(a, q, col_pos):
        """Record context, counts; if at locus record alt/ref read details."""
        qlen = a.query_length or len(a.query_sequence)
        qs = a.query_sequence
        bqs = a.query_qualities
        skip = a.is_secondary or a.is_supplementary or a.is_qcfail
        if not skip:
            for d in range(-W, W + 1):
                qq = q + d
                p = col_pos + d
                if p in ctx and 0 <= qq < len(qs):
                    ctx[p].append(qs[qq].upper())
        if col_pos == POS0 and not skip:
            base = qs[q].upper()
            locus_counts[base] += 1
            base_q_dist[int(bqs[q]) // 10 * 10] += 1
            info = dict(
                qname=a.query_name, strand="-" if a.is_reverse else "+",
                qpos=q, qlen=qlen, dist_to_start=q, dist_to_end=qlen - 1 - q,
                base=base, bq=int(bqs[q]), mapq=int(a.mapping_quality),
                nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                dup=bool(a.is_duplicate), flag=a.flag, cigar=a.cigarstring,
                start=a.reference_start + 1,
                mate_chr=a.next_reference_name,
                mate_pos=None if a.mate_is_unmapped else a.next_reference_start + 1,
            )
            # mismatch list
            mism = []
            try:
                for (rpos, qp2) in zip(*[iter([])]*2) if False else []:
                    pass
                for pair in a.get_aligned_pairs():
                    rpos, qp2 = pair
                    if rpos is None or qp2 is None:
                        continue
                    rb = None
                # simpler: use get_aligned_pairs(with_seq=True)
            except Exception:
                pass
            mism = []
            try:
                for (rpos, qp2, rseq) in a.get_aligned_pairs(with_seq=True):
                    if rpos is None or qp2 is None or rseq is None:
                        continue
                    qb = qs[qp2].upper()
                    if qb != rseq.upper():
                        mism.append(dict(pos=rpos + 1, ref=rseq.upper(), alt=qb,
                                         bq=int(bqs[qp2]), is_locus=(rpos == POS0)))
            except Exception as e:
                mism = [dict(err=str(e))]
            if a.query_length and a.query_qualities is None:
                info["bq"] = None
            # neighbor base qualities
            info["neighbor_bqs"] = [int(bqs[qq]) for qq in range(max(0, q - 4), min(qlen, q + 5))]
            # soft clip
            sc = sum(l for op, l in (a.cigartuples or []) if op == 4) if a.cigartuples else 0
            info["softclip"] = sc
            info["mismatches"] = mism
            if not skip:
                alt_reads.append(info)

    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0):
        col_pos = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None or a.query_qualities is None:
                # still count deletions at locus
                if col_pos == POS0 and q is None and not (a.is_secondary or a.is_supplementary or a.is_qcfail):
                    locus_counts["del_or_skip"] += 1
                continue
            process_read(a, q, col_pos)
        done_locus = done_locus or col_pos == POS0

    def modal(l):
        return Counter(l).most_common(1)[0][0] if l else None
    out["consensus_context_11bp_around_locus"] = "".join(
        modal(ctx[POS0 + d]) for d in range(-W, W + 1))
    out["locus_base_counts_primary"] = dict(locus_counts)
    out["locus_baseq_decade_hist"] = {str(k): v for k, v in sorted(base_q_dist.items())}
    # mate support for alt reads
    for info in alt_reads:
        if info.get("mate_chr") == CHROM and info.get("mate_pos") and not info["dup"]:
            for m in bam.fetch(CHROM, max(0, info["mate_pos"] - 5), info["mate_pos"] + 5):
                if m.query_name != info["qname"] or m.is_secondary or m.is_supplementary:
                    continue
                if m.reference_start <= POS0 < (m.reference_end or 0) and m.query_qualities:
                    for (rp, qp) in m.get_aligned_pairs():
                        if rp == POS0 and qp is not None:
                            info["mate_at_locus"] = dict(
                                base=m.query_sequence[qp].upper(),
                                bq=int(m.query_qualities[qp]))
    out["alt_reads_detail"] = alt_reads
    return out


report = {}
bt = bam_access.open_tumor()
report["tumor_ctx"] = inspect(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
report["normal_ctx"] = inspect(bn, "normal"); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0135/derived_context.json", "w") as fh:
    json.dump(report, fh, indent=1, default=str)
print(json.dumps(report, indent=1, default=str))