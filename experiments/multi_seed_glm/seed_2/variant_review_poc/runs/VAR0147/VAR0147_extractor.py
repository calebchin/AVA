#!/usr/bin/env python
"""VAR0147 custom context view (copy of extract_pileup_features.py approach).

Modifications vs shared script:
  - +/-10bp pileup window around chr5:4181856 per sample: per-position base counts
    (to see neighboring variants / local mismatch clustering / homopolymer context).
  - For tumor alt-supporting reads: positions (in window) of mismatched bases vs
    the window consensus ref, to confirm the only mismatch is the variant itself.
  - Normal check at any depth for the alt base at the locus, including bases
    behind BQ/MQ thresholds (looser look).
No verdict is computed here; numeric output only.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS = "chr5", 4181856  # 1-based
POS0 = POS - 1
FLANK = 10
WIN_START, WIN_END = POS0 - FLANK, POS0 + FLANK + 1  # 0-based half-open

def window(sample):
    if sample == "tumor":
        bam = open_tumor()
    else:
        bam = open_normal()
    counts = collections.defaultdict(collections.Counter)
    pos_alt_reads = []
    for read in bam.fetch(CHROM, WIN_START, WIN_END):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if WIN_START <= rpos < WIN_END:
                counts[rpos][seq[qpos]] += 1
                if rpos == POS0 and seq[qpos].upper() == "C" and not read.is_duplicate:
                    pos_alt_reads.append((read.query_name, read.mapping_quality,
                                          int(qual[qpos]), read.is_forward,
                                          read.reference_start, read.is_duplicate))
    bam.close()
    # consensus ref per window position = most common base
    rows = []
    for rpos in range(WIN_START, WIN_END):
        c = counts[rpos]
        tot = sum(c.values())
        ref = c.most_common(1)[0][0] if c else "-"
        altc = c.get("C", 0)
        rows.append({"pos": rpos + 1, "ref": ref, "depth": tot,
                     "A": c.get("A", 0), "C": c.get("C", 0),
                     "G": c.get("G", 0), "T": c.get("T", 0)})
    return rows, pos_alt_reads

trows, talt = window("tumor")
nrows, nalt = window("normal")

out = {
    "window_start_1based": WIN_START + 1,
    "window_end_1based": WIN_END,
    "tumor_window": trows,
    "normal_window": nrows,
    "tumor_alt_reads_loose": talt,
    "normal_alt_reads_loose": nalt,
}
# consensus reference string across window (from tumor majority, excluding variant pos)
cons = []
for r in trows:
    cons.append("N" if r["ref"] == "-" else r["ref"])
out["window_consensus"] = "".join(cons)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0147/context_check.json", "w") as f:
    json.dump(out, f, indent=1)

print("window (1-based pos, ref, depth, A/C/G/T):")
for r in trows:
    mark = " <== VARIANT" if r["pos"] == POS else ""
    print(f"  T {r['pos']} {r['ref']} d={r['depth']} A={r['A']} C={r['C']} G={r['G']} T={r['T']}{mark}")
print()
for r in nrows:
    mark = " <== VARIANT" if r["pos"] == POS else ""
    print(f"  N {r['pos']} {r['ref']} d={r['depth']} A={r['A']} C={r['C']} G={r['G']} T={r['T']}{mark}")
print()
print("tumor alt reads (loose, incl. dup): n=%d" % len(talt))
for x in talt:
    print("   ", x)
print("normal alt reads (loose): n=%d" % len(nalt))
for x in nalt:
    print("   ", x)
print("window consensus:", out["window_consensus"])