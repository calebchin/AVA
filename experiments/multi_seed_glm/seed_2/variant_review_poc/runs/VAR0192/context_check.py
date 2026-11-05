#!/usr/bin/env python
"""Custom supplemental features for VAR0192 (my copy; not the shared script).

Adds: NM distribution of REF reads (baseline alt-read NM against), and a
 +/-70bp window scan of mismatch positions per read class, to detect local
 co-misalignment or a neighboring variant context. Reads only alignments.
"""
import sys, os, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 115833229, "T", "A"
POS0 = POS1 - 1
WIN = 70
out = {}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    ref_nms, alt_nms = [], []
    alt_mismatch_positions = Counter()
    ref_mismatch_positions = Counter()
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            # ref base at this reference position (use pileup ref seq unavailable; use REF only at variant pos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            is_alt_read = False
            if p == POS0:
                if base == ALT:
                    is_alt_read = True
                    if nm is not None:
                        alt_nms.append(nm)
                    bq = aln.query_qualities[qp] if aln.query_qualities else None
                elif base == REF:
                    if nm is not None:
                        ref_nms.append(nm)
            # mismatch positions within window (only at positions where base != expected);
            # we do not have the reference sequence here, so instead count non-consensus
            # mismatches as: for alt reads, record every position where that read's base
            # differs from the modal base at that pileup column (proxy for local errors).
        # end pileup loop
    # second pass per-position modal base, restricted to reads overlapping variant
    out.setdefault(name, {}).update(
        ref_nm_n=len(ref_nms),
        ref_nm_mean=(round(st.mean(ref_nms), 2) if ref_nms else None),
        ref_nm_median=(st.median(ref_nms) if ref_nms else None),
        ref_nm_histogram=dict(Counter(ref_nms)),
        alt_nm_histogram=dict(Counter(alt_nms)),
    )
    bam.close()

# Window scan: modal-base mismatch profile around the locus in tumor, split by
# reads that carry the ALT at POS0 vs those that do not.
def scan(name, opener):
    bam = opener()
    reads_meta = {}
    cols = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if abs(p - POS0) > WIN:
            continue
        obs = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            obs.append((aln.query_name, aln.query_sequence[qp].upper()))
        cols[p] = obs
        for qn, b in obs:
            reads_meta.setdefault(qn, {"has_alt": False})
            if p == POS0 and b == ALT:
                reads_meta[qn]["has_alt"] = True
    mism = {"alt": Counter(), "ref": Counter()}
    depth_profile = {p: len(v) for p, v in cols.items()}
    for p, obs in cols.items():
        if p == POS0:
            continue
        cnt = Counter(b for _, b in obs)
        if not cnt:
            continue
        modal, _ = cnt.most_common(1)[0]
        for qn, b in obs:
            if b != modal:
                cls = "alt" if reads_meta.get(qn, {}).get("has_alt") else "ref"
                mism[cls][abs(p - POS0)] += 1
    bam.close()
    return {
        "nonmodal_mism_vs_modal_by_offset": {k: dict(sorted(v.items())) for k, v in mism.items()},
        "n_reads_alt": sum(1 for v in reads_meta.values() if v["has_alt"]),
        "n_reads_ref": sum(1 for v in reads_meta.values() if not v["has_alt"]),
        "median_window_depth": st.median(depth_profile.values()) if depth_profile else None,
    }

out["tumor_window_scan"] = scan("tumor", bam_access.open_tumor)
out["normal_window_scan"] = scan("normal", bam_access.open_normal)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0192/context_check.json", "w") as f:
    json.dump(out, f, indent=2, sort_keys=True)
print(json.dumps(out, indent=2, sort_keys=True))