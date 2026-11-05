#!/usr/bin/env python
"""VAR0228 supplemental 4: authoritative-vs-reference verification for alt reads:
MD/NM tags, get_aligned_pairs(with_seq=True) at the locus and 17037897, exact
query bases. Uses only the two alignment files via bam_access. No verdict.
"""
import argparse, json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

ap = argparse.ArgumentParser()
ap.add_argument("--chrom", required=True)
ap.add_argument("--pos", required=True, type=int)
ap.add_argument("--ref", required=True)
ap.add_argument("--alt", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
pos0 = a.pos - 1
HOT0 = 17037897 - 1
alt = a.alt.upper()

out = {"locus1": a.pos, "hot1": 17037897}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = []
    for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != alt:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            d = dict(qname=aln.query_name, NM=aln.get_tag("NM") if aln.has_tag("NM") else None,
                     MD=aln.get_tag("MD") if aln.has_tag("MD") else None,
                     mapq=aln.mapping_quality, rev=aln.is_reverse)
            # bases at locus & hotspot via aligned pairs (with_seq)
            d["hot_base"] = None
            d["locus_seq_base"] = aln.query_sequence[qpos].upper()
            try:
                pairs = aln.get_aligned_pairs(with_seq=True)
            except Exception:
                pairs = []
            for q, r, s in pairs:
                if q is None or r is None:
                    continue
                if r == HOT0:
                    d["hot_base"] = aln.query_sequence[q].upper() if aln.query_sequence else None
                    d["hot_ref_base"] = s.upper() if s else None
                    d["hot_qpos"] = q
                if r == pos0:
                    d["locus_ref_base"] = s.upper() if s else None
                    d["locus_qpos"] = q
            recs.append(d)
    out[tag] = recs
    bam.close()

with open(a.out, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))