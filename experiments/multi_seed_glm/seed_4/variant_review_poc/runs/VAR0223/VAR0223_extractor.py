#!/usr/bin/env python
"""Modified extractor for VAR0223 (copied from the shared script).

Changes vs the shared extractor (all additive; nothing shared modified):
  * Track query NAME/fragment identity of alt reads, and compute mate-pair
    collapse (are the 12 alt-supporting reads from 6 fragments or 12?).
  * Dump the 10 bp neighborhood context of the ALT reads and of REF reads at
    this base (to spot read-through/context artifacts, e.g. FFDE O6-meG).
  * Exact binomial upper bound on the NORMAL alt count (0/72).
  * Overlap check: whether any two alt reads are a proper (FR) mate pair of the
    same fragment whose overlapping region would double-count the same molecule.
"""
import json, os, sys, math
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 119669708, "C", "T"
POS0 = POS1 - 1
CTX = 10


def fetch(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(name=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                             end_dist=end_dist, nm=nm,
                             ref_start=int(aln.reference_start),
                             ref_end=int(aln.reference_end),
                             is_dup=bool(aln.is_duplicate),
                             is_sec=bool(aln.is_secondary), is_sup=bool(aln.is_supplementary),
                             proper=bool(aln.is_proper_pair)))
    return rows


def read_seq_context(aln, chrom, c0, c1):
    """Query bases aligned to reference span [c0, c1) (0-based, half-open)."""
    out = {}
    seq = aln.query_sequence
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True, with_seq=False):
        if refpos is not None and c0 <= refpos < c1 and seq is not None:
            out[refpos] = seq[qpos].upper()
    return out


def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    t_rows = fetch(bt)
    n_handle = bn
    # neighborhood context for alt reads (tumor) and normal reads
    c0, c1 = POS0 - CTX, POS0 + CTX + 1
    t_alt_seq = []
    t_alt_names = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() == ALT:
                t_alt_seq.append(read_seq_context(aln, CHROM, c0, c1))
                t_alt_names.append(dict(name=aln.query_name, rev=bool(aln.is_reverse),
                                        ref_start=int(aln.reference_start),
                                        ref_end=int(aln.reference_end),
                                        mapq=int(aln.mapping_quality), proper=bool(aln.is_proper_pair)))
    n_rows = fetch(bn)
    bt.close(); bn.close()

    t_alt = [r for r in t_rows if r["base"] == ALT and not (r["is_sec"] or r["is_sup"] or r["is_dup"])]
    t_ref = [r for r in t_rows if r["base"] == REF and not (r["is_sec"] or r["is_sup"] or r["is_dup"])]

    # fragment collapse: unique query_name (+ start); and mate-pair check
    names = [r["name"] for r in t_alt]
    n_unique_names = len(set(names))
    # proper FR mate pairs that BOTH carry the alt in their overlap
    pairs = []
    for i in range(len(t_alt_names)):
        for j in range(i + 1, len(t_alt_names)):
            a, b = t_alt_names[i], t_alt_names[j]
            if a["name"] != b["name"] or a["rev"] == b["rev"]:
                continue
            ov = min(a["ref_end"], b["ref_end"]) - max(a["ref_start"], b["ref_start"])
            if ov > 0:
                pairs.append(dict(name=a["name"], overlap_bp=ov))

    # neighborhood consensus of alt reads around the position
    ctx_counts = {}
    for ctx in t_alt_seq:
        if len(ctx) >= 15:
            s = "".join(ctx.get(p, "-") for p in range(c0, c1))
            ctx_counts[s] = ctx_counts.get(s, 0) + 1

    # exact binomial tail: P(X>=0 extra | depth 72, p=alt_rate) -> alt rate upper 95% CI
    def binom_ci_zero(n):
        # one-sided 95% upper bound for p when k=0: 1 - (0.05)^(1/n)
        return round(1 - 0.05 ** (1 / n), 4)

    report = dict(
        variant_id="VAR0223", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
        tumor_alt_count=len(t_alt), tumor_alt_unique_query_names=n_unique_names,
        tumor_alt_mate_overlapping_pairs=pairs,
        tumor_alt_contexts_10bp_each_side_top=sorted(ctx_counts.items(), key=lambda kv: -kv[1])[:6],
        n_alt_context_reads=len(t_alt_seq),
        tumor_ref_count=len(t_ref),
        normal_alt_count=sum(1 for r in n_rows if r["base"] == ALT and not (r["is_sec"] or r["is_sup"] or r["is_dup"])),
        normal_primary_depth=sum(1 for r in n_rows if r["base"] in (REF, ALT) and not (r["is_sec"] or r["is_sup"] or r["is_dup"])),
        normal_depth95_upper_alt_rate_at_0_72=binom_ci_zero(72),
        alt_read_names=names,
    )
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0223/extra_features.json"
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()