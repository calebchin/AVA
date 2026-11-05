"""VAR0334 custom read-level views (modified copy of extract_pileup_features.py logic).

Additions vs. the shared extractor:
  * ref-read NM distribution for both samples (alt-vs-ref NM comparison)
  * fractional cycle position of the alt base within each alt read
  * local mismatch burden on the alt reads over a +/-25bp window (misalignment check)
  * local read-consensus sequence context around the locus (homopolymer / GC-rich check)
  * neighbors: mismatches on the alt reads at other positions in the window
No verdict logic; evidence only.
"""
import json
import os
import statistics as st
import sys

import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 85048685, "G", "A"
POS0 = POS1 - 1
WIN = 25


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect_reads(bam):
    """All primary reads spanning POS0, with aligned-pair walk over the window."""
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rec = dict(
                qname=aln.query_name, is_rev=aln.is_reverse, mapq=aln.mapping_quality,
                nm=nm, softclip=softclip_len(aln), ref_start=aln.reference_start,
                ref_end=aln.reference_end, qlen=aln.query_length or (len(aln.query_sequence) or None),
                qpos=qpos, seq=aln.query_sequence, quals=aln.query_qualities,
                cigartuples=aln.cigartuples, pair_proper=aln.is_proper_pair,
                mate_start=(aln.next_reference_start),
            )
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            else:
                rec["base"], rec["bq"] = None, None
            reads.append(rec)
    return reads


def window_mismatches(rec, ref_seq_map):
    """Count mismatched bases for this read across POS0-W .. POS0+W (aligned pairs only)."""
    mm = 0
    total = 0
    try:
        pairs = rec.get("pairs")
    except Exception:
        pairs = None
    return None  # replaced below by direct walk


def aligned_pairs_mm(aln_seq, cigartuples, ref_start, cons):
    """Walk CIGAR and compare to consensus; return (mismatches, compared)."""
    mm = compared = 0
    rpos = ref_start
    qpos = 0
    first_mm_positions = []
    for op, length in cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(length):
                rp = rpos + i
                qp = qpos + i
                if rp in cons:
                    compared += 1
                    if aln_seq[qp].upper() != cons[rp]:
                        mm += 1
                        if len(first_mm_positions) < 10:
                            first_mm_positions.append(rp)
            rpos += length
            qpos += length
        elif op == 1:  # I
            qpos += length
        elif op == 4:  # S
            qpos += length
        elif op == 2:  # D
            rpos += length
        elif op == 3:  # N
            rpos += length
    return mm, compared, first_mm_positions


def main():
    out = {"variant_id": "VAR0334", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT,
           "window_bp": WIN}

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect_reads(bam)
        # consensus from ref reads with BQ>=30 at the locus (majority per window position)
        # Build window consensus by walking every read over the window.
        votes = {}  # rpos -> {base: count}
        for r in reads:
            if r["cigartuples"] is None or r["seq"] is None:
                continue
            rpos = r["ref_start"]
            qpos = 0
            for op, length in r["cigartuples"]:
                if op in (0, 7, 8):
                    for i in range(length):
                        votes.setdefault(rpos + i, {}).setdefault(r["seq"][qpos + i].upper(), 0)
                        votes[rpos + i][r["seq"][qpos + i].upper()] += 1
                    rpos += length
                    qpos += length
                elif op == 1 or op == 4:
                    qpos += length
        cons = {}
        for rp, cnt in votes.items():
            cons[rp] = max(cnt.items(), key=lambda kv: kv[1])[0]
        context = "".join(cons.get(POS0 + d, "-") for d in range(-10, 11))

        ref_r = [r for r in reads if r["base"] == REF]
        alt_r = [r for r in reads if r["base"] == ALT]
        other_r = [r for r in reads if r["base"] not in (REF, ALT) and r["base"] is not None]

        def nm_agg(rs):
            vals = [r["nm"] for r in rs if r["nm"] is not None]
            if not vals:
                return None
            return dict(n=len(vals), mean=round(float(st.mean(vals)), 2),
                        median=st.median(vals), min=min(vals), max=max(vals),
                        frac_nm_le1=round(sum(1 for v in vals if v <= 1) / len(vals), 3))

        alt_detail = []
        for r in alt_r:
            mm, compared, mm_pos = aligned_pairs_mm(r["seq"], r["cigartuples"], r["ref_start"], cons)
            qlen = r["qlen"]
            frac = round(r["qpos"] / (qlen - 1), 3) if (qlen and r["qpos"] is not None) else None
            from_end = min(r["qpos"], qlen - 1 - r["qpos"]) if qlen else None
            alt_detail.append(dict(
                qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
                mapq=r["mapq"], nm=r["nm"], qpos=r["qpos"], qlen=qlen,
                frac_cycle=frac, dist_to_near_end=from_end,
                ref_start=r["ref_start"], ref_end=r["ref_end"],
                window_mm=mm, window_compared=compared, window_other_mm_pos=mm_pos,
                softclip=r["softclip"], mate_start=r["mate_start"], proper_pair=r["pair_proper"]))

        # per-window-position alt observations (is the alt base at neighboring positions too?)
        alt_by_pos = {}
        for r in reads:
            if r["cigartuples"] is None or r["seq"] is None:
                continue
            rpos = r["ref_start"]
            qpos = 0
            for op, length in r["cigartuples"]:
                if op in (0, 7, 8):
                    for i in range(length):
                        if r["seq"][qpos + i].upper() == ALT:
                            alt_by_pos[rpos + i] = alt_by_pos.get(rpos + i, 0) + 1
                    rpos += length
                    qpos += length
                elif op in (1, 4):
                    qpos += length

        out[tag] = dict(
            primary_depth=len(reads),
            ref_count=len(ref_r), alt_count=len(alt_r), other_count=len(other_r),
            ref_nm=nm_agg(ref_r), alt_nm=nm_agg(alt_r), other_nm=nm_agg(other_r),
            window_consensus_context_minus10_plus10=context,
            ref_majority_at_site=max(votes.get(POS0, {}).values(), default=0),
            alt_reads_detail=alt_detail,
            alt_base_counts_in_window_minus25_plus25={
                str(k): v for k, v in sorted(alt_by_pos.items(), key=lambda kv: kv[0])},
        )
        bam.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0334/evidence_custom.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()