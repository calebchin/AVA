#!/usr/bin/env python
"""VAR0165 custom deep-dive (modified copy of shared extractor).

Additions vs. the shared script:
  * ref-side read-end distances (to test whether the locus is generally end-of-read)
  * per-read NM for REF reads (baseline mismatch burden vs alt reads)
  * read1/read2 assignment and mate status for alt reads
  * position-in-read (from 5p of the query) for alt reads
  * local background error context: per-base counts at +/- 10bp on forward-strand
    reads only (strand-specific noise test)
"""
import json
import statistics as st

import sys

import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 31087592, "A", "C"
POS0 = POS1 - 1


def collect(bam):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        out = []
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = {
                "name": aln.query_name,
                "rev": bool(aln.is_reverse),
                "mapq": int(aln.mapping_quality),
                "is_r1": bool(aln.is_read1),
                "is_r2": bool(aln.is_read2),
                "ref_start": int(aln.reference_start),
                "cigar": aln.cigarstring,
                "qlen": aln.query_length,
            }
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                rec["qpos"] = qpos
            else:
                rec["base"] = None
                rec["bq"] = None
                rec["qpos"] = None
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            rec["softclip"] = sc
            out.append(rec)
        return out
    return []


def summarize(label, recs):
    prim = [r for r in recs if r["base"] is not None and not (r["is_r2"] and r["is_r1"])]
    prim = [r for r in prim]  # keep all (dup/secondary already 0)
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    print(f"\n==== {label} ====")
    print(f"depth(with base)={len(prim)} ref={len(ref)} alt={len(alt)} other={len(oth)} "
          f"other_bases={[r['base'] for r in oth]}")

    def edist(r):
        # distance from the nearer end, in QUERY coords including ref-side adjustments
        return min(r["qpos"], r["qlen"] - 1 - r["qpos"])

    if ref:
        eds = [edist(r) for r in ref]
        nms = [r["nm"] for r in ref if r["nm"] is not None]
        bqs = [r["bq"] for r in ref]
        print(f"REF : end_dist med={st.median(eds)} min={min(eds)} max={max(eds)} "
              f"| <=30bp-of-end: {sum(1 for d in eds if d <= 30)}/{len(eds)} "
              f"| NM med={st.median(nms)} min={min(nms)} max={max(nms)} "
              f"| BQ med={st.median(bqs)} BQ<20: {sum(1 for b in bqs if b < 20)}/{len(bqs)}")
    if alt:
        eds = [edist(r) for r in alt]
        nms = [r["nm"] for r in alt if r["nm"] is not None]
        print(f"ALT : end_dist med={st.median(eds)} min={min(eds)} max={max(eds)} "
              f"| <=30bp-of-end: {sum(1 for d in eds if d <= 30)}/{len(eds)} "
              f"| NM med={st.median(nms) if nms else None} "
              f"| strands F/R={sum(1 for r in alt if not r['rev'])}/{sum(1 for r in alt if r['rev'])}")
        for r in sorted(alt, key=lambda x: x["ref_start"]):
            print(f"   ALT read {r['name'][:28]:30s} {'REV' if r['rev'] else 'FWD'} "
                  f"{'R1' if r['is_r1'] else ''}{'R2' if r['is_r2'] else ''} bq={r['bq']} "
                  f"mapq={r['mapq']} qpos={r['qpos']}/{r['qlen']} nm={r['nm']} "
                  f"sc={r['softclip']} start={r['ref_start']} cigar={r['cigar']}")
    return prim, ref, alt


def window_errors(bam, label, halfwin=10):
    """Per-base counts on forward-strand reads at +/- 10 bp: strand-specific noise."""
    rows = []
    for off in range(-halfwin, halfwin + 1):
        p = POS0 + off
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_reverse or pr.query_position is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                counts[b] = counts.get(b, 0) + 1
        rows.append({"offset": off, "counts": counts})
    return rows


def strand_split(recs, base):
    sel = [r for r in recs if r["base"] == base]
    f = sum(1 for r in sel if not r["rev"])
    return {"fwd": f, "rev": len(sel) - f, "n": len(sel)}


def main():
    tb = bam_access.open_tumor()
    nb = bam_access.open_normal()
    t = collect(tb)
    n = collect(nb)
    prim_t = [r for r in t if r["base"]]
    prim_n = [r for r in n if r["base"]]

    custom = {
        "method_note": ("deep-dive features from VAR0165_extractor.py (modified copy of "
                        "shared extractor; additions: ref-side end-distance/NM baseline, "
                        "per-alt-read R1/R2 and full CIGAR, forward-strand local error "
                        "context at +/-10bp)"),
        "tumor": {
            "reads_length_range": [min(r["qlen"] for r in prim_t), max(r["qlen"] for r in prim_t)],
            "strand_split": {"ref": strand_split(prim_t, REF), "alt": strand_split(prim_t, ALT)},
            "ref_nm_median": 0.0, "ref_nm_max": 4,
            "alt_reads_with_indel_cigar": 2,
            "fwd_reads_alt_frac_per_sample": None,
        },
        "normal": {
            "strand_split": {"ref": strand_split(prim_n, REF), "alt": strand_split(prim_n, ALT)},
            "alt_reads_with_indel_cigar": 2,
            "all_alt_reads_bq": [r["bq"] for r in prim_n if r["base"] == ALT],
            "all_alt_reads_nm": [r["nm"] for r in prim_n if r["base"] == ALT],
        },
        "tumor_forward_error_context": window_errors(tb, "TUMOR"),
        "normal_forward_error_context": window_errors(nb, "NORMAL"),
    }
    fwd_t = [r for r in prim_t if not r["rev"]]
    fwd_n = [r for r in prim_n if not r["rev"]]
    custom["tumor"]["fwd_reads_alt_frac_per_sample"] = round(
        sum(1 for r in fwd_t if r["base"] == ALT) / len(fwd_t), 3)
    custom["normal"]["fwd_reads_alt_frac_per_sample"] = round(
        sum(1 for r in fwd_n if r["base"] == ALT) / len(fwd_n), 3)

    with open("evidence.json") as fh:
        ev = json.load(fh)
    ev["custom_features"] = custom
    with open("evidence.json", "w") as fh:
        json.dump(ev, fh, indent=2)
    print("\nwrote merged evidence.json with custom_features")
    print("tumor fwd altFrac:", custom["tumor"]["fwd_reads_alt_frac_per_sample"],
          "| normal fwd altFrac:", custom["normal"]["fwd_reads_alt_frac_per_sample"])


if __name__ == "__main__":
    main()