#!/usr/bin/env python
"""VAR0178 custom extractor (modified copy; not the shared script).

Changes vs shared extractor:
  * ref-read NM / BQ / end-distance baselines for comparison against alt reads
  * per-alt-read mismatch list vs reference (positions + base qualities) to test
    for a misalignment cluster around the variant base
  * +/-10bp window scan of all base counts in TUMOR and NORMAL (local noise floor)
  * reads only via bam_access; no labels/annotations.
"""
import collections, json, statistics as st, sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0178/extra_features.json"
CHROM, REF, ALT, POS1 = "chr3", "C", "A", 18745244
POS0 = POS1 - 1


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam):
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            rec = dict(qpos=qpos, base=aln.query_sequence[qpos].upper(),
                       bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                       mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                       ref_start=int(aln.reference_start),
                       ref_end=(int(aln.reference_end) if aln.reference_end else None),
                       read_len=qlen,
                       end_dist=min(qpos, qlen - 1 - qpos), nm=None)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            recs.append(rec)
    return recs


def alt_mismatch_detail(bam, rec):
    """Fetch the alignment whose read carries the ALT base and list its mismatches
    against the reference (query-orientation), including the variant itself."""
    out = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        if int(aln.reference_start) != rec["ref_start"]:
            continue
        if ALT not in (aln.query_sequence[rec["qpos"]].upper(),):
            continue
        quals = aln.query_qualities
        mm = []
        for qp, rp in aln.get_aligned_pairs():
            if qp is None or rp is None:
                continue
            if qp >= len(aln.query_sequence) or rp >= len(bam.references):
                continue
            rbam_base = aln.query_sequence[qp].upper()
            ref_base = aln.get_reference_sequence().upper()  # not per-position
            mm.append((qp, rp + 1, rbam_base))
        # compare with reference sequence of the chromosome
        tid = bam.get_tid(CHROM)
        refseq = None
        try:
            refseq = bam.get_reference_sequence(tid).upper()
        except Exception:
            refseq = None
        if refseq:
            mm = [(qp, rp + 1, aln.query_sequence[qp].upper())
                  for qp, rp in aln.get_aligned_pairs(with_seq=False)
                  if qp is not None and rp is not None
                  and aln.query_sequence[qp].upper() != refseq[rp]
                  and aln.query_sequence[qp].upper() in "ACGT"]
        out.append(dict(
            strand=("-" if rec["is_rev"] else "+"), bq_at_var=rec["bq"],
            mapq=rec["mapq"], qpos_var=rec["qpos"], read_len=rec["read_len"],
            end_dist=rec["end_dist"], nm=rec["nm"],
            ref_start=rec["ref_start"], ref_end=rec["ref_end"],
            mismatches=[dict(qpos=q, refpos=r, ref="?", read=b,
                             bq=(quals[q] if quals else None)) for q, r, b in mm],
            mismatch_offsets_from_var=sorted(abs(q - rec["qpos"]) for q, _, _ in mm),
            distinct_mismatch_bq=[(quals[q] if quals else None) for q, _, _ in mm if q != rec["qpos"]]))
        break
    return out[0] if out else dict(note="alt alignment not re-found", ref_start=rec["ref_start"],
                                   qpos_var=rec["qpos"])


def window_scan(bam, half=10):
    scan = []
    for p in range(POS1 - half, POS1 + half + 1):
        p0 = p - 1
        cnt = collections.Counter()
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                cnt[aln.query_sequence[pr.query_position].upper()] += 1
        scan.append(dict(pos=p, counts=dict(cnt)))
    return scan


def main():
    bt = bam_access.open_tumor()
    tn = collect(bt)
    tref = [r for r in tn if r["base"] == REF]
    talt = [r for r in tn if r["base"] == ALT]
    tumor = dict(
        primary_n=len(tn),
        base_counts={b: sum(1 for r in tn if r["base"] == b) for b in sorted({r["base"] for r in tn})},
        ref_nm=agg([r["nm"] for r in tref]), ref_bq=agg([r["bq"] for r in tref]),
        ref_end_dist=agg([r["end_dist"] for r in tref]),
        ref_strand_fwd=sum(1 for r in tref if not r["is_rev"]),
        ref_strand_rev=sum(1 for r in tref if r["is_rev"]),
        alt_detail=[alt_mismatch_detail(bt, r) for r in talt],
    )
    tumor["window_scan"] = window_scan(bt)

    bn = bam_access.open_normal()
    nn = collect(bn)
    nref = [r for r in nn if r["base"] == REF]
    normal = dict(
        primary_n=len(nn),
        base_counts={b: sum(1 for r in nn if r["base"] == b) for b in sorted({r["base"] for r in nn})},
        ref_nm=agg([r["nm"] for r in nref]), ref_bq=agg([r["bq"] for r in nref]),
        ref_end_dist=agg([r["end_dist"] for r in nref]),
    )
    normal["window_scan"] = window_scan(bn)
    bt.close(); bn.close()

    report = dict(variant_id="VAR0178", chrom=CHROM, pos=POS1, ref=REF, alt=ALT,
                  tumor=tumor, normal=normal)
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    # console summary
    print("TUMOR base_counts:", tumor["base_counts"])
    print("TUMOR ref_nm:", tumor["ref_nm"], "ref_bq:", tumor["ref_bq"],
          "ref_end_dist:", tumor["ref_end_dist"])
    print("TUMOR ref strands f/r:", tumor["ref_strand_fwd"], "/", tumor["ref_strand_rev"])
    for d in tumor["alt_detail"]:
        print("ALT read:", json.dumps(d)[:600])
    print("TUMOR scan:", json.dumps(tumor["window_scan"]))
    print("NORMAL base_counts:", normal["base_counts"])
    print("NORMAL ref_nm:", normal["ref_nm"])
    print("NORMAL scan:", json.dumps(normal["window_scan"]))
    print("wrote", OUT)


if __name__ == "__main__":
    main()