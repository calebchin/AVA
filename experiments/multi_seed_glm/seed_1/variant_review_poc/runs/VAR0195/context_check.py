#!/usr/bin/env python
"""Custom context check for VAR0195 (modifications vs shared extractor, made by
the adjudicator, run from a private copy only):
  1) per-position mismatch profile across a +/-25bp window around the locus in
     tumor and normal -- is this locus a sequencing-error hotspot?
  2) fragment identity of alt reads (query_name + mate start) to test the
     duplicate-stack hypothesis beyond 'distinct ref_start' alone;
  3) local sequence context +/-5bp around the locus from alt and ref reads
     (homopolymer / low-complexity check).
Reads only the two alignment files via bam_access. No labels, no annotations.
"""
import json, collections, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr2", 8550639          # 1-based
POS0 = POS - 1
WIN = 25
ALT, REF = "A", "G"


def window_profile(bam, label):
    """Count bases at every column in the window (low-BQ included)."""
    counts = collections.Counter()          # (pos0, base) -> n
    depth = collections.Counter()           # pos0 -> depth
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        if p0 < POS0 - WIN or p0 > POS0 + WIN:
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment.query_sequence
            if q is None or r.query_position is None:
                continue
            depth[p0] += 1
            counts[(p0, q[r.query_position].upper())] += 1
    return counts, depth


def main():
    out = {"variant_id": "VAR0195", "chrom": CHROM, "pos": POS}
    for opener, label in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        bam = opener()
        counts, depth = window_profile(bam, label)
        prof = {}
        for p0 in sorted(depth):
            p1 = p0 + 1
            per = {}
            for (pp, b), n in counts.items():
                if pp == p0:
                    per[b] = n
            nonref = {b: n for b, n in per.items() if b.upper() != REF and p0 == POS0 - 0}
            # non-ref counts at every window position except the candidate itself
            mism = {b: n for b, n in per.items() if b.upper() != REF and p0 != POS0}
            prof[str(p1)] = {"depth": depth[p0], "nonref_total": sum(mism.values()),
                             "nonref": {k.upper(): v for k, v in mism.items()}}
        # candidate column detail
        cand = prof.get(str(POS), {})
        out[label] = {"window_profile": prof, "candidate_col": cand}
        bam.close()

    # fragment-level detail for tumor alt reads
    bam = bam_access.open_tumor()
    alts = []
    local_ctx_alts, local_ctx_refs = collections.Counter(), collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        for r in col.pileups:
            if r.is_del or r.is_refskip or r.query_position is None:
                continue
            aln = r.alignment
            q = aln.query_sequence
            b = q[r.query_position].upper()
            ctx = q[max(0, r.query_position - 5): r.query_position + 6].upper()
            if b == ALT:
                alts.append({
                    "qname": aln.query_name,
                    "strand": "-" if aln.is_reverse else "+",
                    "read_start": aln.reference_start + 1,
                    "mate_start": (aln.next_reference_start + 1) if aln.next_reference_id >= 0 else None,
                    "is_duplicate": bool(aln.is_duplicate),
                    "ctx5+5": ctx,
                })
            elif b == REF:
                local_ctx_refs[ctx] += 1
            if b == ALT:
                local_ctx_alts[ctx] += 1
    out["tumor_alt_fragments"] = alts
    out["tumor_alt_fragment_key_set"] = sorted({"%s:%s:%s" % (a["qname"], a["read_start"], a["mate_start"]) for a in alts})
    out["tumor_alt_context_counts"] = dict(local_ctx_alts)
    out["tumor_ref_top_contexts"] = dict(local_ctx_refs.most_common(5))
    bam.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_check.json"), "w") as f:
        json.dump(out, f, indent=1)
    # console summary
    print("candidate col:", out["tumor"]["candidate_col"] if "tumor" in out else "?")
    print("alt fragments:", json.dumps(alts, indent=1))
    print("unique fragment keys:", len(out["tumor_alt_fragment_key_set"]), "/", len(alts))
    tw = out["tumor"]["window_profile"]
    hot = {p: v for p, v in tw.items() if v["nonref_total"] >= 3}
    print("tumor window columns with >=3 non-ref reads (excl candidate):", json.dumps({p: v for p, v in hot.items() if p != str(POS)}, indent=1))
    nn = {p: v for p, v in out["normal"]["window_profile"].items() if v["nonref_total"] >= 3}
    print("normal window columns with >=3 non-ref reads:", json.dumps(nn, indent=1))
    print("alt contexts:", out["tumor_alt_context_counts"])
    print("ref top contexts:", out["tumor_ref_top_contexts"])


if __name__ == "__main__":
    main()