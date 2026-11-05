"""Custom deep-dive for VAR0060 chr15:37614558 T>A.
Adds: ref-read NM distribution, per-read mismatch positions and local sequence
context for alt reads, plus a +/-60bp neighbor pileup to spot nearby variant
signal that could indicate a misalignment cluster. Uses shared venv only.
"""
import json
import os
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

POS = 37614558  # 1-based
CHROM = "chr15"
REF, ALT = "T", "A"
POS0 = POS - 1


def mism_offsets(aln, chrom, pos0):
    """Per-read mismatch positions (query offsets relative to pos) across a +/-60 window."""
    mm = {}
    for rec in aln.fetch(chrom, max(0, pos0 - 60), pos0 + 60):
        if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
            continue
        if not rec.query_sequence or rec.query_alignment_start is None:
            continue
        if not (rec.reference_start <= pos0 < (rec.reference_end or 0)):
            continue  # read does not actually cover the locus
        qo = rec.query_alignment_start
        seq = rec.query_sequence
        qual = rec.query_qualities
        refseq = rec.get_reference_sequence()
        refpos_list = rec.get_reference_positions(full_length=False)
        diffs = {}
        aln_pairs = rec.get_aligned_pairs(matches_only=True)
        for rpos, qpos in aln_pairs:
            if pos0 - 60 <= rpos <= pos0 + 60 and qpos is not None and 0 <= qpos < len(seq):
                rbase = refseq[rpos - rec.reference_start] if (rpos - rec.reference_start) < len(refseq) else None
                qb = seq[qpos]
                if rbase and qb.upper() != rbase.upper():
                    diffs[rpos - pos0] = (rbase, qb, int(qual[qpos]) if qual is not None else None)
        key = (rec.query_name, rec.reference_start, rec.is_reverse)
        mm[key] = {
            "nm": rec.get_tag("NM") if rec.has_tag("NM") else None,
            "mismatches_in_window": diffs,
            "base_at_pos": seq[qo + (pos0 - rec.reference_start)] if (qo + (pos0 - rec.reference_start)) < len(seq) else None,
            "bq_at_pos": int(qual[qo + (pos0 - rec.reference_start)]) if qual is not None and (qo + (pos0 - rec.reference_start)) < len(qual) else None,
            "mapq": rec.mapping_quality,
            "mq_tags": {t: rec.get_tag(t) for t in ("SA", "XA") if rec.has_tag(t)},
        }
    return mm


def main():
    out = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        aln = opener()
        m = mism_offsets(aln, CHROM, POS0)
        aln.close()
        ref_nms = [v["nm"] for v in m.values() if v["base_at_pos"] and v["base_at_pos"].upper() == REF]
        alt_reads = {k: v for k, v in m.items() if v["base_at_pos"] and v["base_at_pos"].upper() == ALT}
        # neighbor pileup: count non-ref, non-alt 'other' alleles within +/-60
        neighbor_alt = []
        for k, v in m.items():
            for rel, (rbase, qb, bq) in v["mismatches_in_window"].items():
                if rel == 0:
                    continue
                if abs(rel) <= 60:
                    neighbor_alt.append((rel, rbase, qb, bq, v["mapq"]))
        neighbor_alt.sort()
        out[name] = {
            "n_primary_reads_window": len(m),
            "ref_read_nm": sorted(ref_nms),
            "ref_nm_median": ref_nms and sorted(ref_nms)[len(ref_nms) // 2] or None,
            "alt_reads": {str(k): v for k, v in alt_reads.items()},
            "neighbor_mismatch_events_count": len(neighbor_alt),
            "neighbor_mismatch_events_capped": neighbor_alt[:40],
        }
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0060_context.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("wrote VAR0060_context.json")


if __name__ == "__main__":
    main()