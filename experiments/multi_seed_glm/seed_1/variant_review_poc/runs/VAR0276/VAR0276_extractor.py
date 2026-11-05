#!/usr/bin/env python
"""VAR0276 custom follow-up: mismatch-context and local-noise view (blinded).

Copied from scripts/extract_pileup_features.py and modified; run only this copy.
Changes vs the original:
  1. For every non-REF read at the locus: use its CIGAR indel ops and NM tag to
     estimate "extra mismatches beyond the variant base" (extra = NM - indels - 1
     for a non-ref base that is itself a mismatch), and record which read end the
     variant base sits on (left vs right) and its distance in bases from that end.
  2. Profile a +/-50 bp window: at each neighboring position, call the majority
     base among primary reads and count reads disagreeing with it ("noise" reads),
     so a local error hotspot / stacked neighbors become visible.
No reference file, no labels, no annotations consulted.
"""
import json
import statistics as st
import pysam  # noqa: F401  (used indirectly by bam_access)
sys_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
import sys
sys.path.insert(0, sys_path)
import bam_access

CHROM, POS1, REF, ALT = "chr4", 79326548, "A", "T"
POS0 = POS1 - 1
WIN = 50


def profile(bam):
    # locus reads
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            reads.append((aln, pr.query_position))

    nonref_detail = []
    for aln, qpos in reads:
        base = aln.query_sequence[qpos].upper()
        if base == REF:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        indel_ops = sum(l for op, l in (aln.cigartuples or []) if op in (1, 2))
        nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
        extra_mm = None
        if nm is not None:
            extra_mm = nm - indel_ops - 1  # this position's base is one of the NM mismatches
        nonref_detail.append(dict(
            base=base, strand=("-" if aln.is_reverse else "+"), bq=bq,
            mapq=int(aln.mapping_quality), qlen=qlen,
            dist_from_left=qpos, dist_from_right=qlen - 1 - qpos,
            closer_end=("left" if qpos < qlen - 1 - qpos else "right"),
            cigar_indel_ops=indel_ops, nm=nm, extra_mismatches_est=extra_mm,
            ref_start=int(aln.reference_start)))

    # +/-50bp window: majority consensus vs disagreeing reads
    per_pos = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - WIN <= p <= POS0 + WIN) or p == POS0:
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            c = counts.setdefault(b, [0, 0])
            c[0] += 1
            if bq < 25:
                c[1] += 1
        tot = sum(c[0] for c in counts.values())
        if not tot:
            continue
        maj, c = max(counts.items(), key=lambda kv: kv[1][0])
        noise = tot - c[0]
        per_pos[p] = dict(depth=tot, maj=maj, noise=noise, noise_frac=round(noise / tot, 3),
                          altT=counts.get(ALT, [0, 0])[0])
    noisy = [(p, v) for p, v in sorted(per_pos.items()) if v["noise_frac"] >= 0.05]
    alt_neighbors = [(p, v["altT"], v["depth"]) for p, v in sorted(per_pos.items()) if v["altT"] > 0]
    return dict(primary_depth=len(reads), nonref_detail=nonref_detail,
                window_positions_with_noise_ge5pct=noisy,
                window_positions_with_alt_T=alt_neighbors)


def main():
    out = dict(variant_id="VAR0276", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
               note="custom mismatch-context follow-up (blinded, reads only)")
    bt = bam_access.open_tumor()
    out["tumor"] = profile(bt); bt.close()
    bn = bam_access.open_normal()
    out["normal"] = profile(bn); bn.close()
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0276/evidence.json"
    with open(path) as fh:
        base = json.load(fh)
    base["custom_followup"] = out
    with open(path, "w") as fh:
        json.dump(base, fh, indent=2)
    compact = {
        k: {
            "primary_depth": v["primary_depth"],
            "nonref_detail": v["nonref_detail"],
            "n_noisy_window_positions": len(v["window_positions_with_noise_ge5pct"]),
            "noisy_window_positions": v["window_positions_with_noise_ge5pct"][:20],
            "window_positions_with_alt_T": v["window_positions_with_alt_T"],
        } for k, v in out.items() if isinstance(v, dict)}
    print(json.dumps(compact, indent=2))


if __name__ == "__main__":
    main()