#!/usr/bin/env python
"""Derived extra features for VAR0038 chr8:112935314 G>A. Read-level only.

Uses bam_access BAM handles + pysam get_aligned_pairs(with_seq=True) to compare
alt-supporting vs ref-supporting reads: NM distribution, mismatch positions in a
window around the variant (shared alternate haplotype / paralog check), and
local indel presence.
"""
import json, statistics as st
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 112935314, "G", "A"
POS0 = POS1 - 1
WIN = 80
INDEL_WIN = 10

def agg(v):
    v = [x for x in v if x is not None]
    if not v:
        return dict(n=0, mean=None, median=None)
    return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3))

report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = {"ref": [], "alt": [], "other": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            g = "alt" if b == ALT else ("ref" if b == REF else "other")
            recs[g].append((aln, qpos))

    prof = {}
    for g in ("ref", "alt", "other"):
        items = recs[g]
        nms, ends5, ends3, mism_by_rel = [], [], [], {}
        n_mism_reads = 0
        indel_reads_near = 0
        for aln, qpos in items:
            try:
                nms.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
            # indels near the site (coordinate-walk the CIGAR)
            refp = aln.reference_start
            for op, ln in (aln.cigartuples or []):
                if op in (1, 4, 3):
                    if op == 1 and abs(refp - POS0) <= INDEL_WIN:
                        indel_reads_near += 1
                        refp += ln
                    continue
                if op == 2:
                    if abs(refp - POS0) <= INDEL_WIN:
                        indel_reads_near += 1
                    refp += ln
                    continue
                refp += ln
            # mismatches within window relative to the variant
            pairs = aln.get_aligned_pairs(with_seq=True)
            local = []
            for q, r, rb in pairs:
                if q is None or r is None:
                    continue
                rb = rb.upper() if rb else None
                if r == POS0:
                    continue
                if abs(r - POS0) > WIN:
                    continue
                qb = aln.query_sequence[q].upper()
                if rb and qb != rb and aln.query_qualities[q] > 15:
                    rel = r - POS0
                    local.append(rel)
                    mism_by_rel[rel] = mism_by_rel.get(rel, 0) + 1
            if local:
                n_mism_reads += 1
            qlen = aln.query_length or len(aln.query_sequence)
            ends5.append(qpos)          # distance to 5' end of alignment (query coords)
            ends3.append(qlen - 1 - qpos)  # distance to 3' end
        prof[g] = dict(
            count=len(items),
            nm=agg(nms),
            pct_reads_with_window_mismatch=round(n_mism_reads / len(items), 3) if items else None,
            reads_with_indel_within10bp=indel_reads_near,
            mean_dist_to_5p=agg(ends5), mean_dist_to_3p=agg(ends3),
            shared_mismatch_positions={f"{k:+d}": v for k, v in sorted(mism_by_rel.items(), key=lambda kv: -kv[1])[:8]},
        )
    report[tag] = prof
    bam.close()

# Alt-read consensus context: the exact read bases flanking the variant (from alt
# reads) vs ref reads, to spot a consistent neighboring haplotype difference.
ctx = {}
for tag in report:
    ctx[tag] = None  # filled in second pass below if needed

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0038/derived_raw.json"
with open(out_path, "w") as fh:
    json.dump(report, fh, indent=1)
print(json.dumps(report, indent=1))