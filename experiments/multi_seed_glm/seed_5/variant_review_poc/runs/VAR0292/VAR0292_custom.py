"""Custom read-level controls for VAR0292 (chr14:105771432 T>C).

Added vs the shared extractor (NOT run on shared script; copy only, shared one untouched):
  - end_dist distribution for REF reads (control for the alt end-clustering signal)
  - read-length distribution and query span for all covering reads
  - start-position spread of ALL primary reads vs alt reads
  - strand-split view of alt read-end dist (forward vs reverse)
  - per-read full table for ref reads with low mapq
  - alt-consensus context: the mismatch profile of alt reads (which other positions
    they disagree at) to see whether alt reads look like a distinct mis-mapped population
"""
import sys, json, statistics, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr14", 105771432, "T", "C"
POS0 = POS1 - 1


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = a.query_qualities[qpos] if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(
                base=base, bq=bq, mapq=int(a.mapping_quality),
                strand=("-" if a.is_reverse else "+"),
                start=int(a.reference_start),
                # distance to read-end in reference/aligned coordinates
                end_dist_l=qpos, end_dist_r=(a.query_length - 1 - qpos),
                qlen=a.query_length, nm=nm,
                cigartuples=a.cigartuples,
                cigar=a.cigar,
                mate_gap_absent=(a.next_reference_start == -1),
            ))
    return rows


def fresh(kind):
    return bam_access.open_tumor() if kind == "tumor" else bam_access.open_normal()


def profile(rows, label):
    ref_r = [r for r in rows if r["base"] == REF]
    alt_r = [r for r in rows if r["base"] == ALT]
    ed_ref = [min(r["end_dist_l"], r["end_dist_r"]) for r in ref_r]
    ed_alt = [min(r["end_dist_l"], r["end_dist_r"]) for r in alt_r]
    qlens = sorted({r["qlen"] for r in rows})
    starts = [r["start"] for r in rows]
    out = dict(
        label=label, n_rows=len(rows),
        ref_n=len(ref_r), alt_n=len(alt_r),
        other_bases=dict(collections.Counter(r["base"] for r in rows if r["base"] not in (REF, ALT))),
        ref_end_dist=dict(min=min(ed_ref), median=statistics.median(ed_ref), max=max(ed_ref),
                          frac_within30=round(sum(1 for d in ed_ref if d <= 30) / max(1, len(ed_ref)), 3),
                          frac_within10=round(sum(1 for d in ed_ref if d <= 10) / max(1, len(ed_ref)), 3)),
        alt_end_dist=dict(values=sorted(ed_alt)),
        qlens=qlens[:10],
        qlen_all_unique=qlens == sorted(set(qlens)),
        start_min=min(starts), start_max=max(starts),
        start_span=max(starts) - min(starts),
        ref_strand=dict(fwd=sum(1 for r in ref_r if r["strand"] == "+"), rev=sum(1 for r in ref_r if r["strand"] == "-")),
        alt_strand=dict(fwd=sum(1 for r in alt_r if r["strand"] == "+"), rev=sum(1 for r in alt_r if r["strand"] == "-")),
        ref_mapq_lt30=sum(1 for r in ref_r if r["mapq"] < 30),
        alt_mapq_lt30=sum(1 for r in alt_r if r["mapq"] < 30),
        alt_table=[dict(strand=r["strand"], bq=r["bq"], mapq=r["mapq"],
                        dl=r["end_dist_l"], dr=r["end_dist_r"], qlen=r["qlen"], nm=r["nm"],
                        start=r["start"], cigar=r["cigar"]) for r in alt_r],
        alt_read_starts=sorted(r["start"] for r in alt_r),
    )
    # where do ref reads sit relative to read ends, per strand
    out["ref_end_dist_by_strand"] = {
        s: dict(values=sorted(min(r["end_dist_l"], r["end_dist_r"]) for r in ref_r if r["strand"] == s))
        for s in ("+", "-")}
    # mismatches elsewhere in alt reads vs ref reads: sample a window +/-15bp
    return out


def mismatch_context(label, kind):
    """Count mismatches to reference within +/-30bp window among reads covering site."""
    res = {"ref": {"n": 0, "mm_hist": collections.Counter()}, "alt": {"n": 0, "mm_hist": collections.Counter()},
           "other": {"n": 0, "mm_hist": collections.Counter()}}
    # simpler: fetch region and compare read sequence to ref via alignment
    for a in fresh(kind).fetch(CHROM, POS0 - 30, POS0 + 30):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if not (a.reference_start <= POS0 < a.reference_end):
            continue
        pairs = a.get_aligned_pairs(with_seq=True)
        mm = 0
        qpos_site = None
        for q, r, base in pairs:
            if q is None or r is None:
                continue
            if r == POS0:
                qpos_site = q
            elif POS0 - 30 <= r <= POS0 + 30 and a.query_sequence[q].upper() != base.upper():
                mm += 1
        if qpos_site is None:
            continue
        base_site = a.query_sequence[qpos_site].upper()
        grp = "alt" if base_site == ALT else ("ref" if base_site == REF else "other")
        slot = res.get(grp)
        if slot is None:
            continue
        slot["n"] += 1
        slot["mm_hist"][mm] += 1
    out = {g: dict(n=v["n"], mm_hist={str(k): v_ for k, v_ in sorted(v["mm_hist"].items())}) for g, v in res.items()}
    print(label, "window(+/-30bp, excl. site) mismatch profiles ->", json.dumps(out))
    return {label: out}


def main():
    t_rows = collect(fresh("tumor"))
    n_rows = collect(fresh("normal"))
    prof = {}
    for rows, name, kind in ((t_rows, "tumor", "tumor"), (n_rows, "normal", "normal")):
        p = profile(rows, name)
        prof[name] = p
        p["mismatch_context"] = mismatch_context(name, kind)  # noqa
        print(json.dumps({k: v for k, v in p.items() if k != "ref_end_dist_by_strand" and k != "mismatch_context"}, default=str))
        print("ref_end_dist_by_strand:", json.dumps(p["ref_end_dist_by_strand"]))
        print()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0292/custom_controls.json", "w") as fh:
        json.dump(prof, fh, indent=2, default=str)


if __name__ == "__main__":
    main()