#!/usr/bin/env python
"""VAR0047 custom extractor: extended read-level context features.

Based on the shared extract_pileup_features.py (copied, not run in place).
Additions versus the shared script:
  1. +-30bp local mismatch landscape: for each read overlapping the candidate
     site, record every query base that disagrees with the reference, so we can
     see whether the ALT reads carry a shared misalignment/error pattern or
     whether the ALT base is isolated.
  2. Per-read CIGAR summary near the site (indel within +-5bp of the variant
     column for alt reads).
  3. Local reference context (20bp each side) reconstructed from read
     sequences to check nearby variant/mismatch clustering.
  4. Mate information for alt reads: mate strand / overlapping mate support
     (same fragment supporting alt twice) and insert-size sanity.
  5. Normal low-BQ alt scan: count T calls in the normal regardless of BQ,
     and the per-read table of any T there.
  6. Neighbor pileup: counts of each base on forward vs reverse strands in the
     tumor at the site (context-only strand skew).
Writes extra keys onto the base evidence report dict.
"""
import json, os, statistics as st, sys
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr8", 70554019, "A", "T"
POS0 = POS1 - 1
INDEL_WIN = 5
CTX = 40


def load_reads(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            rows.append(dict(a=a, qpos=qpos))
    return rows


def mismatch_landscape(a):
    """Map query-position -> (ref-base, query-base, BQ) for all mismatches,
    using the MD-free approach: compare query bases against pileup-consensus ref
    reconstructed from the dominant base at each covered reference position."""
    out = []
    if a.query_sequence is None or a.reference_start is None:
        return out
    seq = a.query_sequence.upper()
    quals = a.query_qualities or []
    for op, l in (a.cigartuples or []):
        pass
    # local reference from any read that spans, via get_aligned_pairs + MD absent:
    # use reference positions of aligned op M/=/X only
    pairs = a.get_aligned_pairs()
    for qp, rp in pairs:
        if qp is None or rp is None or abs(rp - POS0) > CTX:
            continue
        b = seq[qp].upper()
        bq = int(quals[qp]) if quals else None
        out.append((rp, b, bq))
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    trows = load_reads(bt)
    nrows = load_reads(bn)

    # local reference: dominant base per position from forward+reverse reads
    perpos = {}
    for r in trows + nrows:
        for rp, b, bq in mismatch_landscape(r["a"]):
            perpos.setdefault(rp, []).append(b)
    refseq = {}
    for rp, bases in sorted(perpos.items()):
        refseq[rp] = (st.mode(bases), len(bases))

    # per-read mismatch table relative to local consensus ref
    def mismatches(bam_row):
        a = bam_row["a"]
        mm = []
        for rp, b, bq in mismatch_landscape(a):
            cons = refseq.get(rp, (None, 0))[0]
            if cons and b != cons.upper():
                mm.append(dict(pos=rp + 1, base=b, ref=cons, bq=bq,
                               dist_to_var=(rp - POS0)))
        return mm

    alt_reads, ref_reads = [], []
    for r in trows:
        a = r["a"]
        qpos = r["qpos"]
        if qpos is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qpos].upper()
        quals = a.query_qualities or []
        entry = dict(
            name=a.query_name, strand=("-" if a.is_reverse else "+"),
            base=base, bq=int(quals[qpos]) if quals else None,
            mapq=a.mapping_quality, ref_start=a.reference_start + 1,
            nm=None,
            mismatches=mismatches(r),
            indel_near=sum(l for op, l in (a.cigartuples or []) if op in (1, 2)
                           and any(abs(p[1] - POS0 if p[1] is not None else 999) <= INDEL_WIN
                                   for p in a.get_aligned_pairs() if (op in (1, 2)) and p[0] is None)),
            mate_rev=(a.is_paired and a.mate_is_reverse),
            proper=a.is_proper_pair, tlen=a.template_length,
        )
        try:
            entry["nm"] = int(a.get_tag("NM"))
        except KeyError:
            entry["nm"] = None
        if base == ALT:
            alt_reads.append(entry)
        elif base == REF:
            ref_reads.append(entry)

    normal_t = []
    for r in nrows:
        a, qpos = r["a"], r["qpos"]
        if qpos is None or a.query_sequence is None:
            continue
        b = a.query_sequence[qpos].upper()
        bq = (int(a.query_qualities[qpos]) if a.query_qualities else None)
        if b == ALT:
            normal_t.append(dict(name=a.query_name, bq=bq, mapq=a.mapping_quality,
                                 strand=("-" if a.is_reverse else "+"),
                                 ref_start=a.reference_start + 1))

    # alt-read mismatch pattern sharing
    alt_mm_positions = [m["pos"] for r in alt_reads for m in r["mismatches"]]
    shared_mm = {p: sum(1 for r in alt_reads if any(m["pos"] == p for m in r["mismatches"]))
                 for p in sorted(set(alt_mm_positions))}

    # strand split of ALL tumor reads at site
    fwd = sum(1 for r in trows if r["a"] and not r["a"].is_reverse)
    rev = sum(1 for r in trows if r["a"] and r["a"].is_reverse)

    # local 40bp window mismatch count for alt vs ref reads (0 except var site)
    def n_other_mm(e):
        return sum(1 for m in e["mismatches"] if m["pos"] != POS1)

    alt_other_mm = [n_other_mm(e) for e in alt_reads]
    ref_other_mm = [n_other_mm(e) for e in ref_reads[:200]]

    ref_context = "".join(refseq.get(POS0 + d, ("-", 0))[0] for d in range(-15, 16))

    report = dict(
        variant_id="VAR0047",
        tumor_total_reads=len(trows),
        tumor_all_reads_strand_fwd=fwd, tumor_all_reads_strand_rev=rev,
        alt_reads=alt_reads,
        ref_read_example_mm=[[m for m in e["mismatches"] if m["pos"] != POS1]
                             for e in ref_reads[:5]],
        alt_read_other_mm_count=dict(n=len(alt_other_mm), mean=round(st.mean(alt_other_mm), 2) if alt_other_mm else None,
                                     median=st.median(alt_other_mm) if alt_other_mm else None,
                                     max=max(alt_other_mm) if alt_other_mm else None),
        ref_read_other_mm=dict(n=len(ref_other_mm), mean=round(st.mean(ref_other_mm), 2) if ref_other_mm else None,
                               median=st.median(ref_other_mm) if ref_other_mm else None,
                               max=max(ref_other_mm) if ref_other_mm else None),
        alt_mm_shared_positions=shared_mm,
        ref_context_31bp=ref_context,
        normal_T_reads=normal_t,
        normal_T_count=len(normal_t),
    )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extended_features.json"), "w") as fh:
        json.dump(report, fh, indent=2, default=str)

    def show(title, val):
        print(f"{title}: {val}")

    show("context(31bp)", ref_context)
    show("alt n", len(alt_reads))
    for e in alt_reads:
        mm_s = ",".join(f"{m['pos']}{m['base']}>{m['ref']}@q{m['bq']}({m['dist_to_var']:+d})" for m in e["mismatches"])
        show(f"ALT {e['name'][:24]} {e['strand']} bq={e['bq']} mq={e['mapq']} nm={e['nm']} other_mm={n_other_mm(e)} mate_rev={e['mate_rev']} indel_near={e['indel_near']}",
             mm_s)
    show("ref other_mm mean/med/max",
         f"{report['ref_read_other_mm']['mean']}/{report['ref_read_other_mm']['median']}/{report['ref_read_other_mm']['max']} (n={len(ref_reads)})")
    show("normal T reads", normal_t)
    show("shared alt-mismatch positions", shared_mm)
    bt.close(); bn.close()


if __name__ == "__main__":
    main()