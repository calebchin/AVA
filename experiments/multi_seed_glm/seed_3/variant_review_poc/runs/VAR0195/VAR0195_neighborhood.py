#!/usr/bin/env python
"""Custom check for VAR0195: neighborhood context around chr2:8550639.

For each column within +/-30 bp of the locus, report the modal primary base and
the count of non-modal bases (BQ >= 20) in tumor and normal. A local
misalignment/sequencing-error hotspot would show elevated non-modal counts
neighboring the locus; a clean neighborhood looks quiet.
"""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr2", 8550639
REF, ALT = "G", "A"
WIN = 30


def scan(bam, sample):
    pos0 = POS - 1
    cols = {}
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p1 = col.reference_pos + 1
        if abs(p1 - POS) > WIN:
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            if bq < 20:
                continue
            counts[base] = counts.get(base, 0) + 1
        depth = sum(counts.values())
        if depth == 0:
            cols[p1] = None
            continue
        modal = max(counts, key=lambda b: counts[b])
        nonmodal = depth - counts[modal]
        cols[p1] = dict(depth=depth, modal=modal, modal_n=counts[modal],
                        nonmodal=nonmodal, alt_present=counts.get(ALT, 0),
                        counts=counts)
    return cols


out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cols = scan(bam, name)
    bam.close()
    noisy = {p: c for p, c in cols.items()
             if c and c["nonmodal"] > 0.05 * c["depth"] and c["nonmodal"] >= 2}
    alt_cols = {p: c["alt_present"] for p, c in cols.items() if c and c["alt_present"] > 0}
    locus = cols.get(POS)
    out[name] = dict(
        locus_modal=locus["modal"] if locus else None,
        locus_alt=locus["alt_present"] if locus else None,
        locus_counts=locus["counts"] if locus else None,
        alt_cols_in_window=alt_cols,
        noisy_neighbor_positions={p: dict(depth=c["depth"], nonmodal=c["nonmodal"],
                                          modal=c["modal"], counts=c["counts"])
                                  for p, c in sorted(noisy.items())},
    )

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0195/neighborhood.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

for name in ("tumor", "normal"):
    d = out[name]
    print(f"{name}({CHROM}): locus_modal={d['locus_modal']} locus_counts={d['locus_counts']}")
    print(f"  alt(=A) columns in +/-{WIN}bp: {d['alt_cols_in_window']}")
    print(f"  noisy neighbors (>5% non-modal, >=2 reads): {d['noisy_neighbor_positions'] or 'none'}")