#!/usr/bin/env python
"""VAR0187 custom view: local misalignment context around the alt reads.
Derived features only; no verdict."""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 58202096, "G", "A"
POS0 = POS1 - 1

out = {}

def inspect(bam, name):
    rec = {"sample": name, "alt_reads": [], "ref_read_mism_at_alt_pos": 0,
           "neighbor_alt_mism_counts": {}, "ref_sequence_window": None}
    # fetch reads spanning the locus
    for aln in bam.fetch(CHROM, POS1 - 1, POS1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        quals = aln.query_qualities
        pairs = aln.get_aligned_pairs(matches_only=False)
        refpos2q = {rp: q for q, rp in pairs if rp is not None and q is not None}
        qpos = refpos2q.get(POS0)
        if qpos is None:
            continue
        base = seq[qpos].upper()
        bq = quals[qpos] if quals is not None else None
        if base != ALT:
            continue
        # describe the alt read: cigar, mismatches near locus, local context
        mism = []
        nm_tag = dict(aln.get_tags()).get("NM", None)
        for q, rp in pairs:
            if q is None or rp is None:
                continue
            if abs(rp - POS0) <= 10:
                mism.append((rp, seq[q].upper(), quals[q] if quals else None))
        # indels within 10bp of locus?
        indel_near = any(op in (1, 2) for op, l in (aln.cigartuples or [])
                         if False)  # placeholder, computed below
        indels_near = []
        rpos = aln.reference_start
        for op, l in (aln.cigartuples or []):
            if op in (1, 2):
                if abs(rpos - POS0) <= 10:
                    indels_near.append({"cig_op": op, "len": l, "ref_pos": rpos + 1})
            if op != 4 and op != 3:
                rpos += l
        end_dist_read = min(qpos, len(seq) - 1 - qpos)
        rec["alt_reads"].append({
            "read_len": len(seq), "qpos": qpos, "end_dist": int(end_dist_read),
            "base": base, "bq": int(bq) if bq is not None else None,
            "mapq": aln.mapping_quality, "strand": "-" if aln.is_reverse else "+",
            "nm": nm_tag, "cigar": aln.cigarstring,
            "mismatch_positions_within_10bp": [(rp + 1, b, int(qq if qq is not None else -1)) for rp, b, qq in mism if b != REF and rp != POS0] if False else None,
            "local_mismatches_10bp": [[rp + 1, b, int(qq) if qq is not None else None] for rp, b, qq in mism if b != REF],
            "indels_near_10bp": indels_near,
            "fragment_start": aln.reference_start + 1,
        })
    # reference sequence context around locus from ref reads
    rec["ref_reads_alt_pos_observed"] = None
    bases = {}
    out[name] = rec

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        inspect(bam, name)
    finally:
        pass

# reference window: get bases at locus +-10 from any high-BQ ref reads (tumor)
bam = bam_access.open_tumor()
for aln in bam.fetch(CHROM, POS0 - 10, POS1 + 10):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_reverse:
        continue
    if aln.mapping_quality >= 60 and aln.query_qualities is not None:
        pairs = aln.get_aligned_pairs()
        seq = aln.query_sequence
        window = []
        ok = True
        for rp in range(POS0 - 10, POS1 + 11):
            qp = dict((rp_, q_) for q_, rp_ in [(p[1], p[0]) for p in pairs if p[0] is not None and p[1] is not None]).get(rp)
            if qp is None:
                ok = False
                break
            window.append(seq[qp].upper())
        if ok:
            out["ref_window_m10_to_p10"] = {"start": POS0 - 10 + 1, "seq": "".join(window), "read_id": aln.query_name}
            break

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0187/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)
print("written")