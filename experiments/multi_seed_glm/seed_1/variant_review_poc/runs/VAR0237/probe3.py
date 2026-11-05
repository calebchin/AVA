#!/usr/bin/env python
"""Probe 3: base calls at offsets -82/-35/+1/-59/-65 for tumor+normal reads at VAR0237 locus."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
OFFSETS = [-82, -65, -59, -35, -1, 0, 1, 2]

out = {}
for samp in ("tumor", "normal"):
    bam = bam_access.open_tumor() if samp == "tumor" else bam_access.open_normal()
    rows = []
    for col in bam.pileup(CHROM, POS0 + min(OFFSETS) - 2, POS0 + max(OFFSETS) + 2,
                          truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pass  # pileup only to warm cache; not needed
    # Instead, fetch spanning reads directly
    for a in bam.fetch(CHROM, POS0 - 90, POS0 + 5):
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        rec = {"name": a.query_name[:12], "mapq": int(a.mapping_quality), "rev": a.is_reverse,
               "start": int(a.reference_start), "end": int(a.reference_end)}
        for off in OFFSETS:
            rp = POS0 + off
            qp = None
            for pair in a.get_aligned_pairs(matches_only=True):
                if pair[1] == rp:
                    qp = pair[0]
                    break
            if qp is None:
                rec[off] = "-"
            else:
                bq = a.query_qualities[qp] if a.query_qualities is not None else 0
                rec[off] = a.query_sequence[qp].upper() + ("" if bq >= 20 else "?")
        rows.append(rec)
    bam.close()
    out[samp] = rows

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe3_out.json", "w") as fh:
    json.dump(out, fh, indent=1)

for samp in ("tumor", "normal"):
    print(f"== {samp}: {len(out[samp])} reads spanning region")
    hdr = "base@0" + "".join(f" {o:+d}" for o in OFFSETS if o != 0) + "  mapq rev  start"
    print(hdr)
    for r in out[samp]:
        base0 = r[0]
        print(base0 + "  " + "  ".join(str(r[o]) for o in OFFSETS if o != 0)
              + f"  {r['mapq']:>3} {('R' if r['rev'] else 'F')}  {r['start']}")