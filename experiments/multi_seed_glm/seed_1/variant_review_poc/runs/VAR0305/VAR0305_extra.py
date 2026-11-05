#!/usr/bin/env python
"""Custom scratch analysis for VAR0305 chr7:150404179 G>A.

Derives extra read-level context beyond the standard extractor:
  1. For the 3 alt-supporting reads: their FULL mismatch profile (base/BQ/end-dist
     at every divergent site) in a +-100bp window -- are they clean reads carrying
     one variant base, or noisy reads full of errors?
  2. Local error background: how many non-consensus bases (esp. low-BQ ones) do
     other reads in the same window show -- is this locus generally noisy?
  3. Mate support: does the mate of each alt read also cover the site, and if so
     what base does it carry?
  4. Read positions of the alt bases relative to read ends.
"""
import os, sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS = "chr7", 150404179  # 1-based
WIN = 100
pos0 = POS - 1
lo, hi = pos0 - WIN, pos0 + WIN + 1


def window_pileup(bam):
    """ref_pos -> list of (read_name, base, bq, is_rev, read). Consensus via majority."""
    per_read = {}
    col_counts = defaultdict(Counter)
    col_bqs = defaultdict(list)
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        rd = {}
        for q, r in aln.get_aligned_pairs():
            if r is None or q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
            rd[r] = (b, bq)
        per_read[aln.query_name] = dict(
            read=aln, sites=rd, is_rev=aln.is_reverse,
            ref_start=int(aln.reference_start or 0), ref_end=int(aln.reference_end or 0),
            mapq=aln.mapping_quality, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
        for r, (b, bq) in rd.items():
            col_counts[r][b] += 1
            if bq is not None:
                col_bqs[r].append(bq)
    consensus = {}
    for r, c in col_counts.items():
        consensus[r] = c.most_common(1)[0][0]
    return per_read, consensus, col_bqs


bt = bam_access.open_tumor()
per_read, consensus, col_bqs = window_pileup(bt)
bt.close()

site = consensus.get(pos0)
print(f"consensus at {CHROM}:{POS} = {site} (candidate ref=G, alt=A)")

# --- mismatch profile of alt-supporting reads ---
alt_reads = [k for k, v in per_read.items() if v["sites"].get(pos0, (None, None))[0] == "A"]
print(f"\nAlt-supporting reads: {len(alt_reads)}")

err_total = 0
err_lowbq = 0
err_ga = 0
err_ga_lowbq = 0
err_by_bq = Counter()
err_change = Counter()
for name, v in per_read.items():
    for r, (b, bq) in v["sites"].items():
        if r == pos0:
            continue
        cb = consensus.get(r)
        if cb and b != cb:
            err_total += 1
            bq_eff = bq if bq is not None else 0
            err_by_bq[min(bq_eff // 10 * 10, 40)] += 1
            err_change[f"{cb}>{b}"] += 1
            if bq_eff < 20:
                err_lowbq += 1
            if cb == "G" and b == "A":
                err_ga += 1
                if bq_eff < 20:
                    err_ga_lowbq += 1
print(f"\nWindow[{lo},{hi}) non-consensus calls (all reads): total={err_total}, <BQ20={err_lowbq}, G>A={err_ga} (of which <BQ20={err_ga_lowbq})")
print("calls-by-BQ-bucket:", dict(sorted(err_by_bq.items())))
print("top changes:", err_change.most_common(8))

out = dict(alt_reads=[])
for name in alt_reads:
    v = per_read[name]
    aln = v["read"]
    qlen = aln.query_length or len(aln.query_sequence)
    sb = v["sites"][pos0]
    mm = []
    for r, (b, bq) in sorted(v["sites"].items()):
        cb = consensus.get(r)
        if cb and b != cb:
            mm.append(dict(pos=r + 1, ref=cb, obs=b, bq=bq,
                           end_dist=min(r - aln.reference_start, aln.reference_end - 1 - r)))
    qpos_site = pos0 - aln.reference_start
    # mate check
    mate = None
    if aln.is_paired and aln.next_reference_name in (aln.reference_name, "=") and aln.next_reference_start is not None:
        m_start = aln.next_reference_start
        mate = dict(mate_start=int(m_start) + 1,
                    mate_pos=int(aln.mate_reference_start) if False else None,
                    overlaps_site=bool(m_start <= pos0 < (m_start + aln.query_length)))
        # try to find mate in window by name+flag pair
        for n2, v2 in per_read.items():
            if n2 == name and v2["read"].reference_start != aln.reference_start:
                mb = v2["sites"].get(pos0)
                mate["mate_base_at_site"] = mb[0] if mb else None
                mate["mate_bq"] = mb[1] if mb else None
                mate["mate_ref_start"] = v2["ref_start"] + 1
    out["alt_reads"].append(dict(
        name=name, strand="-" if v["is_rev"] else "+", mapq=v["mapq"], nm=v["nm"],
        ref_start=int(aln.reference_start) + 1, query_len=qlen,
        site_base_qpos_bq=sb[1], site_end_dist=min(qpos_site, qlen - 1 - qpos_site),
        n_mismatches_in_window=len(mm), mismatches=mm, mate=mate))

print("\n--- alt reads detail ---")
print(json.dumps(out["alt_reads"], indent=1, default=str))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0305/extra_context.json", "w") as fh:
    json.dump(dict(window=[lo, hi], consensus_site=site, err_total=err_total,
                   err_lowbq=err_lowbq, err_ga=err_ga, err_ga_lowbq=err_ga_lowbq,
                   err_by_bq=dict(err_by_bq), err_change=dict(err_change),
                   alt_reads=out["alt_reads"]), fh, indent=2, default=str)
print("\nsaved extra_context.json")