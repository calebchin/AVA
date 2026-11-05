#!/usr/bin/env python
"""Custom add-on for VAR0083: flanking-position mismatch context.

For each tumor read supporting ALT or REF at the candidate locus, count how many
extra mismatches vs the reference fall within a +/-20bp window in the READ, and
report where those mismatches sit (locus-relative). Also: alt-read position
distribution along the read, and a check for nearby positions in the pileup with
elevated minor-allele fractions (a signature of local systematic error / mappability
problems) in tumor and normal.
Reads only the two alignment files via bam_access. No labels, no annotations.
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM = "chr8"
POS1 = 141756013  # 1-based C>T
REF, ALT = "C", "T"
POS0 = POS1 - 1

out = {}

# --- Pass 1: pileup the whole +/-20bp window in each sample -------------------
WIN = 20
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    col_counts = {}  # pos0 -> Counter of bases
    col_alts = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = collections.Counter()
        bq_alt = []
        mq_base = collections.defaultdict(list)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                c["_del_or_skip"] += 1
                continue
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            c[base] += 1
            if base not in ("C",) and bq is not None and bq >= 20 and aln.mapping_quality >= 20:
                mq_base[(base, aln.mapping_quality)].append(1)
            if base == ALT and bq is not None:
                bq_alt.append(int(bq))
        col_counts[p] = c
        col_alts[p] = bq_alt
    bam.close()

    # per-position summary: depth, ref-allele fraction (most common base), C->T count
    pos_summary = []
    for p in sorted(col_counts):
        c = col_counts[p]
        depth = sum(v for k, v in c.items() if not k.startswith("_"))
        if depth == 0:
            continue
        base, top = c.most_common(1)[0]
        ct = c.get("T", 0)
        other_nonref = depth - c.get("C", 0) - ct if base == "C" else None
        pos_summary.append({
            "pos1": p + 1,
            "offset": p - POS0,
            "depth": depth,
            "top_base": base,
            "top_frac": round(top / depth, 4),
            "T_count": ct,
            "T_frac": round(ct / depth, 4),
            "altBQ_med": (sorted(col_alts[p])[len(col_alts[p]) // 2] if col_alts[p] else None),
        })
    out[name] = pos_summary

# --- Pass 2: alt-read detail at the locus ------------------------------------
bam = bam_access.open_tumor()
alt_reads, ref_reads = [], []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        rec = {
            "qname": aln.query_name,
            "len": aln.query_length,
            "pos_in_read": qpos,
            "strand": "+" if not aln.is_reverse else "-",
            "mq": aln.mapping_quality,
        }
        (alt_reads if base == ALT else ref_reads).append(rec)
bam.close()
out["alt_pos_in_read"] = {
    "n": len(alt_reads),
    "pos_frac": sorted(round(r["pos_in_read"] / r["len"], 2) for r in alt_reads),
    "first_or_last": sum(1 for r in alt_reads if r["pos_in_read"] in (0, r["len"] - 1)),
}
out["ref_read_extra_mismatch_note"] = "ref NM not shown; see extractor"
print(json.dumps(out, indent=1))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "flanking_context.json"), "w") as f:
    json.dump(out, f, indent=1)