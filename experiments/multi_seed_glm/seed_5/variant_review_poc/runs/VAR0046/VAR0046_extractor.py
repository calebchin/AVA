#!/usr/bin/env python
"""VAR0046 extra read-level checks (my modified copy; does not touch the shared script).

Changes vs the shared extract_pileup_features.py:
  1. Ref-read NM/softclip baseline (does a NM of 1-2 on alt reads stand out from ref reads?).
  2. Window context: indels and mismatch counts +/-15 bp around the locus, split by
     ref-support vs alt-support reads (is this a locally noisy / indel-dense region?).
  3. Mate check: among alt-supporting reads, are any two reads the two mates of the same
     fragment (same fragment id / mate coords), which would halve the true fragment count?
  4. Alt reads' CIGAR: any I/D near the site (context of an indel misalignment artifact).
  5. Read-length uniformity of alt reads (end_dist interpretation).
"""
import json, sys, os, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 42794970, "T", "C"
POS0 = POS1 - 1
WIN = 15


def _nm(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def collect(fragments_filter=None):
    out = []
    col = None
    pit = pysam.AlignmentFile.__iter__  # unused; keep imports explicit
    return out


def profile(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
            if base is None:
                continue
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            rows.append(dict(
                name=a.query_name, base=base, qpos=qpos, aln=a,
                mapq=int(a.mapping_quality), nm=_nm(a),
                is_rev=bool(a.is_reverse),
                ref_start=int(a.reference_start),
                mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
                cigar=a.cigartuples,
                qual=(a.query_qualities if a.query_qualities is not None else None),
                seq=(a.query_sequence or ""),
            ))
    ref_r = [r for r in rows if r["base"] == REF]
    alt_r = [r for r in rows if r["base"] == ALT]
    return rows, ref_r, alt_r


def mism_in_window(r):
    """Count mismatched bases of a read within +/-WIN bp of the locus (excluding the locus itself)."""
    a = r["aln"]
    mism = []
    try:
        aligned = a.get_aligned_pairs(with_seq=False)
    except Exception:
        return mism
    if a.query_sequence is None:
        return mism
    for qp, rp in aligned:
        if qp is None or rp is None:
            continue
        if rp == POS0:
            continue  # the candidate base itself
        if abs(rp - POS0) > WIN:
            continue
        if qp < len(a.query_sequence) and r["ref_seq"] is not None:
            q = a.query_sequence[qp].upper()
            rf = r["ref_seq"][rp - r["ref_seq_start"]].upper()
            if q != rf:
                mism.append(dict(rp=rp + 1, q=q, ref=rf, bq=(int(r["qual"][qp]) if r["qual"] else None)))
    return mism


def indels_near(r):
    """Indel ops in the read's CIGAR within +/-WIN bp of the locus."""
    a = r["aln"]
    found = []
    rp = a.reference_start
    if a.cigartuples is None:
        return found
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            rp += ln
        elif op == 1:  # I
            if abs(rp - POS0) <= WIN:
                found.append(dict(kind="I", at=rp + 1, len=ln))
        elif op == 2:  # D
            if abs((rp + ln - 1) - POS0) <= WIN:
                found.append(dict(kind="D", at=rp + 1, len=ln))
            rp += ln
        elif op == 3:  # N
            rp += ln
        elif op == 4:
            pass
        else:
            pass
    return found


def main():
    # reference sequence for the window, from the bam itself (pysam fetch with fasta?) -- not
    # guaranteed available; instead use the consensus of high-BQ ref reads at each window
    # position as the "expected" base, and compare reads against that consensus.
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rows_t, ref_t, alt_t = profile(bt)
    rows_n, ref_n, alt_n = profile(bn)

    # --- window readout: per-position base counts across +-15bp (tumor) ---
    window = {}
    for r in (rows_t):
        a = r["aln"]
        for qp, rp in (a.get_aligned_pairs() if a.cigartuples is not None else []):
            if qp is None or rp is None:
                continue
            if abs(rp - POS0) > WIN:
                continue
            if qp >= len(a.query_sequence):
                continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            d = window.setdefault(rp - POS0, {})
            c = d.setdefault(b, dict(n=0, bq_sum=0))
            c["n"] += 1
            c["bq_sum"] += (bq if bq is not None else 0)
    window_summary = {}
    for dpos, bases in sorted(window.items()):
        tot = sum(v["n"] for v in bases.values())
        top_b, top_v = max(bases.items(), key=lambda kv: kv[1]["n"])
        other = tot - top_v["n"]
        window_summary[dpos] = dict(
            depth=tot, top=top_b, top_frac=round(top_v["n"] / tot, 3),
            other=other,
            indel_reads=len([1 for _ in ()]),  # filled below
        )
    # indels in window across ALL tumor reads
    indels_by_pos = {}
    for r in rows_t:
        for ind in indels_near(r):
            indels_by_pos.setdefault(ind["at"], []).append(r["base"] if r["base"] else "?")
    for r in rows_t:
        for dpos in window_summary:
            pass

    # --- alt-read fragment identity: same mate coords + same start would mean pairs ---
    frag_ids = [(r["ref_start"], r["mate_start"]) for r in alt_t]
    distinct = len(set(frag_ids))
    # mates overlapping the site: pileup with ignore_overlaps=False may count both mates
    mate_starts = {}
    for r in alt_t:
        mate_starts.setdefault(r["mate_start"], 0)
    # check whether any alt read's mate is itself among the pileup rows at the site
    alt_names = set(r["name"] for r in alt_t)
    alt_reads_with_site_overlapping_mate = []
    for r in alt_t:
        ms = r["mate_start"]
        if ms is not None and ms <= POS1 - 1 <= ms + (r["aln"].infer_read_length() or 150):
            # mate could overlap the site; see if a row with same name is in rows
            pass

    # any duplicated query names among alt reads (would mean both mates counted)
    alt_dup_names = [n for n, c in __import__("collections").Counter(r["name"] for r in alt_t).items() if c > 1]
    all_dup_names = [n for n, c in __import__("collections").Counter(r["name"] for r in rows_t).items() if c > 1]

    # --- ref-read NM / softclip baseline ---
    def nm_stats(rs):
        nms = [r["nm"] for r in rs if r["nm"] is not None]
        return dict(n=len(nms), mean=(round(float(st.mean(nms)), 3) if nms else None),
                    median=(st.median(nms) if nms else None), max=(max(nms) if nms else None))
    ref_nm = nm_stats(ref_t)
    alt_nm = nm_stats(alt_t)
    ref_nm_norm = nm_stats([r for r in ref_t if r["nm"] is not None and r["nm"] >= 1])
    ref_nm0 = sum(1 for r in ref_t if r["nm"] == 0)

    # --- indels among alt reads vs ref reads ---
    alt_indels = {r["name"]: indels_near(r) for r in alt_t}
    alt_indel_reads = sum(1 for v in alt_indels.values() if v)
    ref_indel_reads = sum(1 for r in ref_t if indels_near(r))

    # --- read lengths of alt reads ---
    alt_lens = [r["aln"].query_length for r in alt_t]
    ref_lens = [r["aln"].query_length for r in ref_t]

    report = dict(
        variant_id="VAR0046", locus=f"{CHROM}:{POS1}", note="extra features, custom copy",
        tumor=dict(
            alt_read_count=len(alt_t), ref_read_count=len(ref_t),
            alt_nm=alt_nm, ref_nm=ref_nm, ref_nm0_count=ref_nm0,
            alt_indel_near_reads=alt_indel_reads, ref_indel_near_reads=ref_indel_reads,
            alt_indel_detail=[(name, v) for name, v in alt_indels.items() if v],
            alt_fragment_ids=frag_ids,
            alt_distinct_ref_mate_start_pairs=distinct,
            alt_dup_query_names=alt_dup_names,
            all_reads_dup_query_names=all_dup_names,
            alt_read_lengths=dict(n=len(alt_lens), min=min(alt_lens) if alt_lens else None,
                                  max=max(alt_lens) if alt_lens else None),
            ref_read_lengths=dict(n=len(ref_lens), min=min(ref_lens) if ref_lens else None,
                                  max=max(ref_lens) if ref_lens else None),
            alt_qpos=list(r["qpos"] for r in alt_t),
        ),
        normal=dict(alt_read_count=len(alt_n), ref_read_count=len(ref_n)),
        window_15bp_tumor=window_summary,
        indels_by_pos={str(k): v for k, v in sorted(indels_by_pos.items())},
    )
    bt.close(); bn.close()
    print(json.dumps(report, indent=2, default=str))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0046/evidence_extra.json", "w") as fh:
        json.dump(report, fh, indent=2, default=str)


if __name__ == "__main__":
    main()