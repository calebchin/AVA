"""Fixed mismatch mapping for VAR0060 via MD tag: offsets of every mismatched
base relative to chr15:37614558, for each primary tumor/normal read covering it.
"""
import json
import os
import sys
import re

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

POS0 = 37614558 - 1
REF, ALT = "T", "A"
WINDOW = 60


def md_offsets(md):
    """Parse MD tag -> list of (ref_offset_from_md_start, alt_base). MD positions are 0-based from read ref start."""
    out = []
    i = 0
    idx = 0
    tokens = re.findall(r"(\d+)|([A-Z])|(\^[A-Z]+)", md)
    for num, base, ins in tokens:
        if num:
            idx += int(num)
        elif base:
            out.append((idx, base))
            idx += 1
        elif ins:
            idx += len(ins)
    return out  # list of (0-based ref offset from read start, read base)


def main():
    out = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        aln = opener()
        recs = []
        for rec in aln.fetch("chr15", POS0 - WINDOW, POS0 + WINDOW):
            if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_unmapped or rec.query_sequence is None or rec.query_alignment_start is None:
                continue
            if not (rec.reference_start <= POS0 < (rec.reference_end or 0)):
                continue
            if not rec.has_tag("MD"):
                continue
            md = rec.get_tag("MD")
            off = dict(md_offsets(md))
            off_rel_to_pos0 = {POS0 + k - rec.reference_start + (0): v for k, v in []}  # placeholder
            # base at locus: find in aligned pairs
            base_at_locus, bq_at_locus = None, None
            for rpos, qpos in rec.get_aligned_pairs(matches_only=True):
                if rpos == POS0:
                    base_at_locus = rec.query_sequence[qpos].upper()
                    bq = rec.query_qualities
                    bq_at_locus = int(bq[qpos]) if bq is not None else None
            # mismatches relative to the locus (0 = locus itself)
            mm = []
            for k, read_base in md_offsets(md):
                rpos = rec.reference_start + k
                if POS0 - WINDOW <= rpos <= POS0 + WINDOW:
                    mm.append((rpos - POS0, read_base, rpos))
            recs.append({
                "qname": rec.query_name,
                "start": rec.reference_start,
                "rev": rec.is_reverse,
                "mapq": rec.mapping_quality,
                "nm": rec.get_tag("NM") if rec.has_tag("NM") else None,
                "base_locus": base_at_locus,
                "bq_locus": bq_at_locus,
                "mm_in_window": mm,
            })
        aln.close()
        alt = [r for r in recs if r["base_locus"] == ALT]
        ref = [r for r in recs if r["base_locus"] == REF]
        out[name] = {
            "n": len(recs),
            "alt_reads": alt,
            "n_ref_reads_with_extra_mm": sum(1 for r in ref if len(r["mm_in_window"]) > 1),
            "ref_mm_excluding_locus_total": sum(len(r["mm_in_window"]) - 1 for r in ref),
            "ref_nm_nonzero": [(r["qname"], r["nm"], r["mm_in_window"]) for r in ref if r["nm"] and r["nm"] > 0][:10],
            "ref_bq_min": min((r["bq_locus"] for r in ref if r["bq_locus"] is not None), default=None),
        }
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0060_md.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote", path)
    # concise console view of alt reads
    for name in out:
        for r in out[name]["alt_reads"]:
            print(name, r["qname"], "start=%d rev=%s mapq=%d nm=%s bq=%d" % (r["start"], r["rev"], r["mapq"], r["nm"], r["bq_locus"]), "mm=%s" % r["mm_in_window"])


if __name__ == "__main__":
    main()