#!/usr/bin/env python
"""Custom read-level evidence extractor for VAR0027 (chr14:52812075 C>T).

Copy of scripts/extract_pileup_features.py, extended with additional features:
  - read-derived local consensus (no external reference file) and per-read local
    mismatch maps around the variant, so we can see whether the alt base is an
    isolated high-quality mismatch or part of a low-quality error cluster;
  - fragment identity via query names (ref_start alone can double-count mates),
    plus mate support at the locus for alt reads;
  - ref-read end-distance and NM background for comparison;
  - insert sizes and local sequence context around the alt base.
Writes extras to evidence_extras.json (merged into evidence.json afterwards).
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 52812075, "C", "T"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extras.json")
FLANK = 60  # local consensus window around the locus


def mismatch_map(read, consensus, window_lo0, window_hi0_exclusive):
    """Return list of (ref_pos0, read_base, bq, offset_from_variant) for columns in
    [window_lo0, window_hi0_exclusive) where read base differs from consensus."""
    cons_pos0, cons = consensus
    out = []
    seq = read.query_sequence
    quals = read.query_qualities
    if seq is None:
        return out
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if not (window_lo0 <= rp < window_hi0_exclusive):
            continue
        idx = rp - cons_pos0
        if idx < 0 or idx >= len(cons):
            continue
        cb = cons[idx]
        rb = seq[qp].upper()
        if rb != cb and cb not in ("N",):
            bq = int(quals[qp]) if quals is not None and qp < len(quals) else None
            out.append(dict(pos0=rp, offset=rp - POS0, base=rb, bq=bq,
                            consensus=cb))
    return out


def build_consensus(bam, chrom, pos0):
    """Majority base per column over primary reads in [pos0-FLANK, pos0+FLANK]."""
    lo, hi = max(0, pos0 - FLANK), pos0 + FLANK
    cols = defaultdict(Counter)
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, truncate=False, ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            cols[rp][aln.query_sequence[qp].upper()] += 1
    cons_pos0, cons = lo, []
    depth_track = []
    for rp in range(lo, hi):
        c = cols.get(rp)
        if not c:
            cons.append("N")
            depth_track.append(0)
            continue
        total = sum(c.values())
        depth_track.append(total)
        base, n = c.most_common(1)[0]
        cons.append(base if (n >= 3 and n / total >= 0.5) else "N")
    return (cons_pos0, cons), depth_track


def collect(bam):
    mm = bam.mapped
    # pileup at the variant column only
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            base = bq = None
            if qp is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qp].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qp])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            rows.append(dict(
                qname=aln.query_name, base=base, bq=bq,
                mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                end_dist=(min(qp, qlen - 1 - qp) if (qp is not None and qlen) else None),
                nm=nm, ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end) if aln.reference_end else None,
                tlen=int(aln.template_length) if aln.template_length is not None else None,
                sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                dup=bool(aln.is_duplicate), qcfail=bool(aln.is_qcfail)))
    # keep primary nonduplicate non-qcfail
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    cons, depth_track = build_consensus(bam, CHROM, POS0)
    # local sequence context (read-derived)
    ci = POS0 - cons[0]
    ctx = "".join(cons[max(0, ci - 10): ci + 11]) if 0 <= ci < len(cons[1]) else None
    ctx = ("".join(cons[1][max(0, ci - 10): ci + 11]) if ctx is None else ctx)
    # per-read local mismatch maps
    for r in prim:
        pass
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    out = dict(
        mapped_alignments=mm,
        consensus_window_center_ctx=ctx,
        fragment_names_alt=sorted({r["qname"] for r in alt}),
        alt_reads=[dict(r, mismatches=None) for r in alt],
        ref_background=dict(
            n=len(ref),
            end_dist=_agg([r["end_dist"] for r in ref]),
            end_dist_le5=sum(1 for r in ref if r["end_dist"] is not None and r["end_dist"] <= 5),
            nm=_agg([r["nm"] for r in ref]),
            bq=_agg([r["bq"] for r in ref]),
            mapq=_agg([r["mapq"] for r in ref]),
            tlen_abs=_agg([abs(r["tlen"]) for r in ref if r["tlen"]]),
        ),
    )
    return out, alt, ref, cons


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    cons_track = {}
    result = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        data, alt, ref, cons = collect(bam)
        # per-alt-read local mismatch maps (tumor has alt reads; do for any sample)
        amm = []
        for r in alt:
            pass
        # need AlignedSegment objects for get_aligned_pairs -> refetch reads
        lo, hi = max(0, POS0 - FLANK), POS0 + FLANK
        read_objs = []
        for aln in bam.fetch(CHROM, lo, hi):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            read_objs.append(aln)
        seqs = {a.query_name: a for a in read_objs}
        mm_alt, mm_by_name = {}, {}
        for name, r in ((r["qname"], r) for r in alt):
            a = seqs.get(name)
            if a is None:
                continue
            m = mismatch_map(a, cons, POS0 - 15, POS0 + 16)
            others = [x for x in m if x["pos0"] != POS0]
            mm_alt[name] = dict(
                strand=("-" if a.is_reverse else "+"),
                variant_bq=r["bq"],
                n_mismatch_pm15=len(m),
                n_mismatch_pm15_excl=len(others),
                bq_lt20_within_pm15=sum(1 for x in others if x["bq"] is not None and x["bq"] < 20),
                mismatches=others,
                tlen=r["tlen"],
                insert_size=abs(r["tlen"]) if r["tlen"] else None,
            )
        # background: mismatch counts within +/-15 for ref reads
        ref_counts = []
        for a in read_objs:
            qp_at = a.get_aligned_pairs(matches_only=True)
            base_at = None
            for qp, rp in qp_at:
                if rp == POS0:
                    base_at = a.query_sequence[qp].upper()
                    break
            if base_at != REF:
                continue
            m = mismatch_map(a, cons, POS0 - 15, POS0 + 16)
            others = [x for x in m if x["pos0"] != POS0]
            ref_counts.append(dict(n_pm15=len(m), n_excl=len(others),
                                   near_variant_pm5=sum(1 for x in others if abs(x["offset"]) <= 5)))
        data["alt_mismatch_maps"] = mm_alt
        data["ref_mismatch_background"] = dict(
            n=len(ref_counts),
            mean_mm_pm15=round(float(st.mean([c["n_pm15"] for c in ref_counts])), 3) if ref_counts else None,
            frac_with_mm_near_variant_pm5=round(sum(1 for c in ref_counts if c["near_variant_pm5"]) / len(ref_counts), 3) if ref_counts else None,
        )
        data["alt_mismatch_maps"] = {k: v for k, v in mm_alt.items()}
        data["ref_background"] = data["ref_background"]
        result[tag] = data
        cons_track[tag] = data.pop("consensus_window_center_ctx")
        bam.close()
    result["context_notes"] = dict(
        read_derived_local_seq_pm10=cons_track,
        variant=REF + ">" + ALT, locus=f"{CHROM}:{POS1}")
    with open(OUT, "w") as fh:
        json.dump(result, fh, indent=2, default=str)
    print("# extras written:", OUT)
    for tag, d in result.items():
        if tag == "context_notes":
            continue
        alt = d.get("alt_reads", [])
        print(f"# {tag}: alt_names={d['fragment_names_alt']} ctx={cons_track[tag]} "
              f"refBG={d['ref_mismatch_background'] if 'ref_mismatch_background' in d else d.get('ref_background')}")
        for name, m in (d.get("alt_mismatch_maps") or {}).items():
            print(f"#   altRead {name}: strand={m['strand']} bq={m['variant_bq']} "
                  f"mm_pm15={m['n_mismatch_pm15']} excl={m['n_mismatch_pm15_excl']} "
                  f"lowBQ_pm15={m['bq_lt20_within_pm15']} offs={[x['offset'] for x in m['mismatches']]}")


if __name__ == "__main__":
    main()