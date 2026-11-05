#!/usr/bin/env python
"""VAR0117 third view: per-read mismatch profiles of the 3 alt reads and the
neighboring sporadic-error reads, to test systematic misalignment vs random error."""
import os, sys, json
import collections
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS, REF, ALT = "chr12", 96869818, "C", "G"
POS0 = POS - 1
LO, HI = POS0 - 30, POS0 + 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mismatch_views.json")


def consensus_at(bam, p0):
    cnt = collections.Counter()
    for rec in bam.fetch(CHROM, p0, p0 + 1):
        if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_qcfail:
            continue
        try:
            pairs = rec.get_aligned_pairs(matches_only=True)
        except Exception:
            continue
        idx = {r: q for q, r in pairs}
        qpos = idx.get(p0)
        if qpos is None or rec.query_sequence is None:
            continue
        bq = int(rec.query_qualities[qpos]) if rec.query_qualities is not None else None
        if bq is not None and bq >= 20:
            cnt[rec.query_sequence[qpos].upper()] += 1
    return cnt.most_common(1)[0][0] if cnt else None


def read_mismatch_profile(rec, consensus, lo, hi):
    """List (ref_pos, read_base, ref_base, bq) mismatches of rec against consensus, in window."""
    mm = []
    try:
        pairs = rec.get_aligned_pairs(matches_only=True)
    except Exception:
        return mm
    idx = {r: q for q, r in pairs}
    for rp in range(lo, hi):
        qpos = idx.get(rp)
        if qpos is None or rec.query_sequence is None:
            continue
        rb = consensus.get(rp)
        if rb is None:
            continue
        b = rec.query_sequence[qpos].upper()
        bq = int(rec.query_qualities[qpos]) if rec.query_qualities is not None else None
        if b != rb:
            mm.append(dict(pos=rp + 1, read_base=b, ref_base=rb, bq=bq))
    return mm


def main():
    bt = bam_access.open_tumor()
    consensus = {}
    for p0 in range(LO, HI + 1):
        consensus[p0] = consensus_at(bt, p0)
    ref_seq_window = {"LO": LO, "HI": HI}
    ref_seq_window["seq"] = "".join(consensus[p0] or "?" for p0 in range(LO, HI + 1))
    ref_seq_window["start_1based"] = LO + 1
    out = {"window_ref_consensus": ref_seq_window, "reads": []}
    seen = set()
    for rec in bt.fetch(CHROM, LO, HI + 1):
        if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_qcfail:
            continue
        try:
            pairs = rec.get_aligned_pairs(matches_only=True)
        except Exception:
            continue
        idx = {r: q for q, r in pairs}
        qpos = idx.get(POS0)
        if qpos is None or rec.query_sequence is None:
            continue
        base = rec.query_sequence[qpos].upper()
        bq = int(rec.query_qualities[qpos]) if rec.query_qualities is not None else None
        if base != REF and not (base == ALT and bq is not None and bq >= 20):
            continue  # ref reads and the 3 high-BQ alt reads only
        if base != REF and (rec.reference_start, rec.query_name) in seen:
            continue
        seen.add((rec.reference_start, rec.query_name))
        mm = read_mismatch_profile(rec, consensus, LO, HI + 1)
        qlen = rec.query_length or len(rec.query_sequence)
        out["reads"].append(dict(
            name=rec.query_name, base_at_locus=base, bq_at_locus=bq,
            is_rev=bool(rec.is_reverse), read1=rec.is_read1, read2=rec.is_read2,
            qpos=qpos, qlen=qlen, ref_start=int(rec.reference_start),
            n_mm_in_61bp_window=len(mm), mismatches=mm))
    bt.close()
    alt_reads = [r for r in out["reads"] if r["base_at_locus"] == ALT]
    # count how many reads share the neighboring sporadic errors
    pos_counts = collections.Counter()
    for r in out["reads"]:
        for mm in r["mismatches"]:
            if mm["pos"] != POS:
                pos_counts[(mm["pos"], mm["read_base"], mm["ref_base"])] += 1
    out["sporadic_error_positions"] = [
        {"pos": k[0], "read_base": k[1], "ref_base": k[2], "n_reads": v}
        for k, v in sorted(pos_counts.items())]
    # do any of the reads with neighboring errors also carry the ALT at the locus?
    out["overlap_alt_and_neighbor_error"] = [
        {"name": r["name"], "n_neighbor_mm": r["n_mm_in_61bp_window"],
         "neighbor_mm_positions": [m["pos"] for m in r["mismatches"] if m["pos"] != POS]}
        for r in alt_reads]
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({"window_ref_consensus": ref_seq_window,
                      "alt_read_mm": out["overlap_alt_and_neighbor_error"],
                      "sporadic": out["sporadic_error_positions"]}, indent=2))
    print(f"# full: {OUT}")


if __name__ == "__main__":
    main()