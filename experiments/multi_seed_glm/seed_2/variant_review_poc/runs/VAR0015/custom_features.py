#!/usr/bin/env python
"""Custom read-level features derived for VAR0015.

Modifications vs the shared extractor (all additive, computed with the same
bam_access helper and no other data):
  * window pileup +-50 bp around the locus: per-column consensus, per-read
    extra-mismatch counts vs consensus (separately for alt-supporting and
    ref-supporting reads) -> tests for a local damage/misalignment hotspot;
  * whether the extra NM-mismatch on alt reads is a nearby column artifact;
  * tumor ref-reads and normal reads carrying the ALT base at any depth
    (already in main report) plus alt-allele evidence in the window;
  * fragment-level grouping of alt reads (distinct reference_start AND strand)
    to confirm no duplicate-family stack;
  * alt allele count in window columns (any nearby G>A cluster).
"""
import json, os, statistics as st
from collections import Counter, defaultdict

import pysam  # noqa: F401  (bam_access uses it)
sys_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
import sys
sys.path.insert(0, sys_path)
import bam_access

CHROM, POS, REF, ALT = "chr20", 63405816, "G", "A"
WIN = 50
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0015/extra_features.json"


def window_profile(bam, pos0, alt_read_names):
    """Per-read mismatch counts vs column consensus across [pos0-WIN, pos0+WIN]."""
    cols = defaultdict(dict)  # refpos0 -> {qname: base}
    for pileup_col in bam.pileup(CHROM, max(0, pos0 - WIN), pos0 + WIN + 1,
                                 stepper="nofilter", max_depth=1_000_000,
                                 min_base_quality=0, ignore_overlaps=False):
        rp = pileup_col.reference_pos
        for pr in pileup_col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            cols[rp][(aln.query_name, aln.is_reverse)] = (aln.query_sequence[qpos].upper(), int(bq))
    # consensus per column (require depth >= 10 and >80% majority to count a 'ref' consensus)
    consensus = {}
    noisy_cols = 0
    lowconf_cols = 0
    for rp, readsmap in sorted(cols.items()):
        bases = Counter(b for b, q in readsmap.values())
        tot = sum(bases.values())
        if tot == 0:
            continue
        top, topn = bases.most_common(1)[0]
        if topn / tot >= 0.8 and tot >= 10:
            consensus[rp] = top
        else:
            noisy_cols += 1
        if tot < 10:
            lowconf_cols += 1
    per_read = defaultdict(list)
    for rp, readsmap in cols.items():
        refb = consensus.get(rp)
        if refb is None:
            continue
        for key, (b, q) in readsmap.items():
            if b != refb:
                per_read[key].append((rp, rp - pos0, b, q))
    return consensus, per_read, noisy_cols, lowconf_cols, len(cols)


def main():
    pos0 = POS - 1
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor),
                        ("normal", bam_access.open_normal)):
        bam = opener()
        # first pass: which reads support ALT at the locus
        alt_reads, ref_reads = [], []
        for pileup_col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True,
                                     stepper="nofilter", max_depth=1_000_000,
                                     min_base_quality=0, ignore_overlaps=False):
            if pileup_col.reference_pos != pos0:
                continue
            for pr in pileup_col.pileups:
                aln, qpos = pr.alignment, pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                rec = dict(name=aln.query_name, rev=aln.is_reverse,
                           start=int(aln.reference_start),
                           base=aln.query_sequence[qpos].upper(),
                           bq=int(aln.query_qualities[qpos]) if aln.query_qualities else 0)
                (alt_reads if rec["base"] == ALT else ref_reads).append(rec)
        alt_keys = {(r["name"], r["rev"]) for r in alt_reads}
        consensus, per_read, noisy_cols, lowconf_cols, n_cols = window_profile(bam, pos0, alt_keys)
        ref_keys = {(r["name"], r["rev"]) for r in ref_reads}
        alt_mm = sorted(len(per_read.get(k, ())) for k in alt_keys)
        ref_mm = [len(per_read.get(k, ())) for k in ref_keys]
        # positions of extra mismatches on alt reads (relative to locus)
        alt_mm_rel = []
        alt_mm_detail = []
        for k in alt_keys:
            for rp, rel, b, q in per_read.get(k, ()):
                alt_mm_rel.append((rel, b, q))
                alt_mm_detail.append(dict(rel=rel, base=b, bq=q))
        frag_fams = Counter((r["start"], r["rev"]) for r in alt_reads)
        # consensus bases around the locus for local sequence context
        ctx = {rp - pos0: consensus.get(rp) for rp in range(pos0 - 6, pos0 + 7)}
        out[tag] = dict(
            window_bp=WIN,
            alt_reads=len(alt_reads), ref_reads=len(ref_reads),
            window_cols=n_cols, noisy_cols_frac=round(noisy_cols / max(n_cols, 1), 3),
            lowconf_cols=lowconf_cols,
            alt_reads_extra_mismatches=dict(n=len(alt_mm), median=(st.median(alt_mm) if alt_mm else None),
                                            max=(max(alt_mm) if alt_mm else None)),
            ref_reads_extra_mismatch_median=(st.median(ref_mm) if ref_mm else None),
            ref_reads_extra_mismatch_frac_gt0=(round(sum(1 for x in ref_mm if x > 0) / len(ref_mm), 3) if ref_mm else None),
            alt_extra_mismatch_positions=alt_mm_detail,
            alt_fragment_families=len(frag_fams),
            ctx_consensus_offset_to_base={str(k): v for k, v in sorted(ctx.items())},
        )
        bam.close()
    # window alt-allele spill: any ALT bases seen in normal within window already covered via
    # per-column pass above (implicit in consensus noise). Add explicit normal alt-in-window:
    bam = bam_access.open_normal()
    pos0n = POS - 1
    spill = defaultdict(Counter)
    for pileup_col in bam.pileup(CHROM, pos0n - WIN, pos0n + WIN + 1, stepper="nofilter",
                                 max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = pileup_col.reference_pos
        for pr in pileup_col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            if b != consensus.get(rp, ""):
                spill[rp - pos0n][b] += 1
    bam.close()
    out["normal_window_nonconsensus_by_offset"] = {
        str(k): dict(v) for k, v in sorted(spill.items())}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2)[:4000])
    print(f"# written: {OUT}")


if __name__ == "__main__":
    main()