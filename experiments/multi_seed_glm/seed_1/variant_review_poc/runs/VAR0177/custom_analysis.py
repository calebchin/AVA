#!/usr/bin/env python
"""Custom read-level supplements for VAR0177 (my own extractor copy's companion).

Adds features the shared extractor does not emit:
  - ref-read NM background (does an NM of 1 equal the locus mismatch itself?)
  - MD-tag-driven mismatch profile of alt vs ref reads in a local window
  - read lengths and alignment end-span of alt reads
  - local base composition / low-complexity sense around the locus
  - position distribution of alt reads across the fragment-start span
  - strand balance of alt reads per fragment-start family
Runs with -I-safe assumptions; touches only the two alignment files.
"""
import os, sys, json, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402
import pysam  # noqa: E402

CHROM, POS1 = "chr22", 16031389
POS0 = POS1 - 1
REF, ALT = "G", "A"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json")


def mismatch_positions(aln, window_lo, window_hi):
    """Use MD tag (reference-derived) to list mismatch ref-offsets in window."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    # walk MD
    pos = aln.reference_start
    mm = []
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if num:
            pos += int(num); num = ""
        if c == "^":  # deletion: consume letters
            i += 1
            d = ""
            while i < len(md) and md[i].isalpha():
                d += md[i]; i += 1
            pos += len(d)
            continue
        # substitution letter(s)
        while i < len(md) and md[i].isalpha() and md[i] != "^":
            mm.append((pos, md[i]))
            pos += 1
            i += 1
        num = ""
    if num:
        pos += int(num)
    return [(p, r) for p, r in mm if window_lo <= p <= window_hi]


def sample_profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr.alignment)
    pri = [a for a in reads if not (a.is_secondary or a.is_supplementary
                                    or a.is_duplicate or a.is_qcfail)]
    win_lo, win_hi = POS0 - 75, POS0 + 75

    def base_at(a):
        for qpos, refpos in a.get_aligned_pairs(matches_only=True):
            if refpos == POS0:
                return a.query_sequence[qpos].upper()
        return None

    prof = {"n_primary": len(pri), "ref": [], "alt": [], "other": 0}
    for a in pri:
        b = base_at(a)
        if b is None:
            prof["other"] += 1
            continue
        entry = {
            "nm": (lambda t: t if t is None else int(t))(_safe_tag(a, "NM")),
            "md_win": mismatch_positions(a, win_lo, win_hi),
            "mapq": int(a.mapping_quality),
            "bq_at": _bq_at(a),
            "qlen": a.query_length or len(a.query_sequence or ""),
            "read_end_span": (int(a.reference_start), int(a.reference_end or -1)),
            "is_rev": bool(a.is_reverse),
            "start": int(a.reference_start),
            "proper": bool(a.is_proper_pair),
            "mate_start": None,
        }
        try:
            if a.has_tag("MC"):
                pos_field = str(a.get_tag("MC"))
            elif a.next_reference_start >= 0:
                pos_field = str(a.next_reference_start)
            else:
                pos_field = None
            entry["mate_start"] = pos_field
        except Exception:
            entry["mate_start"] = None
        prof["ref" if b == REF else ("alt" if b == ALT else "other")].append(entry)

    def summarize(group):
        if not group:
            return {"n": 0}
        nmd = [e["nm"] for e in group if e["nm"] is not None]
        mms_per = []
        end_off = []
        for e in group:
            mdw = e["md_win"]
            if mdw is None:
                continue
            # count mismatches EXCLUDING the candidate locus itself
            oth = [(p, r) for p, r in mdw if p != POS0]
            mms_per.append(len(oth))
            # offset of candidate mismatch from nearest read end
        start_min = min(e["start"] for e in group)
        end_max = max(e["read_end_span"][1] for e in group)
        return {
            "n": len(group),
            "nm_counts": dict(Counter(nmd)),
            "extra_mm_per_read_median": float(st.median(mms_per)) if mms_per else None,
            "extra_mm_per_read_max": max(mms_per) if mms_per else None,
            "ref_start_min": start_min,
            "read_end_max": end_max,
            "qlen_counts": dict(Counter(e["qlen"] for e in group)),
        }
    prof["ref_summary"] = summarize(prof["ref"])
    prof["alt_summary"] = summarize(prof["alt"])
    prof["alt_detail"] = prof["alt"]
    prof["ref_detail"] = [
        {"nm": e["nm"], "mapq": e["mapq"], "bq_at": e["bq_at"], "start": e["start"],
         "is_rev": e["is_rev"], "md_win": e["md_win"]} for e in prof["ref"]
    ]
    # local neighborhood composition from all primary reads
    nbhd = {}
    for off in (-2, -1, 0, 1, 2):
        p = POS0 + off
        cnt = Counter()
        for a in pri:
            for qpos, refpos in a.get_aligned_pairs(matches_only=True):
                if refpos == p:
                    cnt[a.query_sequence[qpos].upper()] += 1
                    break
        nbhd[off] = dict(cnt)
    prof["neighborhood_base_counts"] = nbhd
    del prof["ref"], prof["alt"]
    return prof


def _safe_tag(a, tag):
    try:
        return a.get_tag(tag)
    except KeyError:
        return None


def _bq_at(a):
    for qpos, refpos in a.get_aligned_pairs(matches_only=True):
        if refpos == POS0:
            q = a.query_qualities
            return int(q[qpos]) if q is not None else None
    return None


def main():
    res = {"variant_id": "VAR0177", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        try:
            res[name] = sample_profile(bam)
        finally:
            bam.close()
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)
    print("wrote", OUT)


if __name__ == "__main__":
    main()