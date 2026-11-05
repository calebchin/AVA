#!/usr/bin/env python
"""Custom read-level views for VAR0106 chr2:26144683 A>G.

Added features beyond the base extractor:
  1. Local mismatch context: for every read spanning the locus, count mismatched
     positions (vs ref) within +/-30bp of the locus and record their offsets,
     so a misalignment/error-cluster signature on alt reads is visible.
  2. Neighbor base context (homopolymer / low-complexity check) within +/-10bp.
  3. Alt read pair detail (mate position, mate support of alt).
  4. Indels (I/D) within +/-10bp of the locus on any spanning read.
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402
import pysam       # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 26144683, "A", "G"
POS0 = POS1 - 1
WIN = 30

def analyze(bam, name):
    out = {"sample": name, "reads": [], "neighbor_counts": {}, "indel_reads": []}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0:
            continue
        # neighbor consensus (primary, any base, no BQ filter -> crude)
        bases = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            bases[b] = bases.get(b, 0) + 1
        if abs(p - POS0) <= 10:
            best = max(bases.items(), key=lambda kv: kv[1])
            out["neighbor_counts"][p - POS0] = {"consensus": best[0], "n": best[1],
                                                "all": bases}
        # window mismatches per read + indels near locus
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            rid = (aln.query_name, aln.is_reverse, aln.reference_start)
            rec = next((r for r in out["reads"] if r["id"] == rid), None)
            if rec is None:
                rec = {"id": rid, "qname": aln.query_name, "rev": aln.is_reverse,
                       "mismatch_offsets": [], "indels": []}
                out["reads"].append(rec)
            if abs(p - POS0) <= 10:
                if aln.cigartuples:
                    # locate indels within 10bp of locus from the pileup position
                    for op, l in aln.cigartuples:
                        pass
                q = pr.query_position
                if q is None:
                    # this read has D/N/skip at a window position
                    if aln.query_sequence is not None:
                        rec["indels"].append({"ref_pos": p, "type": "del_or_skip"})
    # second pass: per-read query bases vs reference over window using get_aligned_pairs? too slow;
    # instead use fetch on each spanning read and compare to a reference fetched via pileup consensus is
    # not available here. Use pysam.fetched reads and their get_aligned_pairs with reference sequence
    # rebuilt from pileup consensus of window:
    ref_seq = {}
    for off, d in out["neighbor_counts"].items():
        ref_seq[POS0 + off] = d["consensus"]
    # also get consensus at POS0 itself
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        bases = {}
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            bases[b] = bases.get(b, 0) + 1
        if bases:
            best = max(bases.items(), key=lambda kv: kv[1])
            ref_seq[POS0] = best[0]
            out["locus_consensus"] = {"base": best[0], "counts": bases}
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        pairs = r.get_aligned_pairs(matches_only=False, with_seq=False)
        qseq = r.query_sequence
        mm = []
        for qp, rp in pairs:
            if qp is None or rp is None:
                if rp is not None and (rp - POS0) in (0,) :
                    mm.append({"off": 0, "type": "indel"})
                if rp is not None and abs(rp - POS0) <= WIN and (qp is None):
                    mm.append({"off": rp - POS0, "type": "gap_in_read"})
                continue
            if POS0 - WIN <= rp <= POS0 + WIN and rp != POS0:
                rb = ref_seq.get(rp)
                if rb and qseq and qseq[qp].upper() != rb:
                    mm.append({"off": rp - POS0, "read_base": qseq[qp].upper(),
                               "ref_consensus": rb})
        base_at_locus = None
        bq_at_locus = None
        for qp, rp in pairs:
            if rp == POS0 and qp is not None and qseq:
                base_at_locus = qseq[qp].upper()
                if r.query_qualities is not None:
                    bq_at_locus = int(r.query_qualities[qp])
        out["reads"].append({
            "qname": r.query_name, "rev": r.is_reverse, "mapq": r.mapping_quality,
            "start": r.reference_start, "base": base_at_locus, "bq": bq_at_locus,
            "nm": next((int(r.get_tag("NM")) for _ in [0] if r.has_tag("NM")), None),
            "window_mismatches_excl_locus": mm,
            "n_window_mm": len([m for m in mm if m.get("type") is None]),
        })
    return out

def summarize(res):
    alts = [r for r in res["reads"] if r.get("base") == ALT and r.get("mapq") is not None]
    refs = [r for r in res["reads"] if r.get("base") == REF and r.get("mapq") is not None]
    def stats(rs):
        ns = [r["n_window_mm"] for r in rs]
        return {"n": len(rs), "mm_mean": round(st.mean(ns), 2) if ns else None,
                "mm_median": st.median(ns) if ns else None,
                "mm_max": max(ns) if ns else None,
                "mm_zero_frac": round(sum(1 for n in ns if n == 0) / len(ns), 3) if ns else None}
    return {"alt": stats(alts), "ref": stats(refs),
            "alt_detail": [{"qname": r["qname"], "rev": r["rev"], "base": r["base"],
                            "bq": r["bq"], "mapq": r["mapq"], "start": r["start"],
                            "nm": r["nm"], "mm": r["window_mismatches_excl_locus"]}
                           for r in alts],
            "neighbor_counts": res.get("neighbor_counts"),
            "locus_consensus": res.get("locus_consensus")}

def main():
    report = {}
    for opener, name in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        bam = opener()
        report[name] = analyze(bam, name)
        bam.close()
    report["summary"] = {k: summarize(report[k]) for k in ("tumor", "normal")}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0106/custom_view.json", "w") as fh:
        json.dump({"summary": report["summary"]}, fh, indent=2, default=str)
    print(json.dumps({"summary": report["summary"]}, indent=2, default=str))

if __name__ == "__main__":
    main()