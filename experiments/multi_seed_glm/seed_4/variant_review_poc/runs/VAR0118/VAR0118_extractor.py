"""VAR0118 custom deep-dive v2 (copy of the shared extractor's logic, extended).

IMPORTANT: the shared extractor compares the STORED query base directly to ref/alt
(no strand complement). Verified: tumor pileup stored bases at the site = {G:105,
A:7}, matching the shared report. So all bases below are STORED bases, compared to a
stored-base pileup consensus over +-15bp (no complementation).

Extras:
  A. per-read mismatch maps vs stored-consensus for ALT reads and a REF sample
     (same mismatch offsets recurring across alt reads => systematic misalignment)
  B. flank consensus + non-consensus counts per offset (local error hotspot)
  C. G->A error baseline in the flank (stored A where consensus is G)
  D. mate/fragment diagnostics for alt reads (mate MQ, insert size, mate pos)
  E. extra reads at the site beyond primary (what flags they carry)
  F. normal per-read alt evidence detail
"""
import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr7", 77064413, "G", "A"   # stored-base encoding, 1-based
POS0 = POS - 1
FLANK = 15


def analyse(bam):
    reads = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped:
            continue
        reads.append(r)

    primary = [r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    # --- stored-base consensus over flank using primary reads
    prof = defaultdict(Counter)
    for r in primary:
        pairs = r.get_aligned_pairs(matches_only=True)
        for qpos, rpos in pairs:
            off = rpos - POS0
            if -FLANK <= off <= FLANK:
                prof[off][r.query_sequence[qpos].upper()] += 1
    consensus = {off: (prof[off].most_common(1)[0][0] if prof[off] else None) for off in range(-FLANK, FLANK + 1)}

    noncons_by_offset = {off: {b: c for b, c in prof.get(off, {}).items() if b != consensus[off]} for off in range(-FLANK, FLANK + 1)}

    # --- per-read records at the site
    alt_recs, ref_recs, extra_recs = [], [], []
    for r in reads:
        qpos_at = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                qpos_at = qpos
                break
        if qpos_at is None:
            continue
        base = r.query_sequence[qpos_at].upper()
        bq = int(r.query_qualities[qpos_at]) if r.query_qualities is not None else None
        mism = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            off = rpos - POS0
            if not (-FLANK <= off <= FLANK):
                continue
            obs = r.query_sequence[qpos].upper()
            if consensus[off] and obs != consensus[off]:
                mism.append({"off": off, "obs": obs, "cons": consensus[off], "bq": int(r.query_qualities[qpos])})
        rec = {
            "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": bq, "mq": int(r.mapping_quality),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "frag_start": r.reference_start + 1,
            "insert": r.template_length,
            "mate_pos": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
            "mate_rev": r.mate_is_reverse,
            "mismatches_vs_consensus": mism,
        }
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            extra_recs.append(rec)
        elif base == ALT:
            alt_recs.append(rec)
        elif base == REF:
            ref_recs.append(rec)

    # --- G->A error baseline (stored A where flank consensus is G), excluding site
    ga_slots = ga_err = 0
    for r in primary:
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            off = rpos - POS0
            if (-FLANK <= off <= FLANK) and off != 0 and consensus[off] == "G":
                ga_slots += 1
                if r.query_sequence[qpos].upper() == "A":
                    ga_err += 1

    # --- alt reads: shared mismatch signatures
    alt_misig = Counter(tuple(sorted((m["off"], m["obs"]) for m in rr["mismatches_vs_consensus"])) for rr in alt_recs)
    ref_misig = Counter(tuple(sorted((m["off"], m["obs"]) for m in rr["mismatches_vs_consensus"])) for rr in ref_recs)

    return {
        "n_reads": len(reads), "n_primary": len(primary),
        "n_alt": len(alt_recs), "n_ref": len(ref_recs), "n_extra": len(extra_recs),
        "extra_flags": {str(k): v for k, v in Counter((("dup" if r.is_duplicate else ""), ("sec" if r.is_secondary else ""),
                                ("supp" if r.is_supplementary else ""), ("qcfail" if r.is_qcfail else "")) for r in reads
                               if (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)).items()},
        "consensus": consensus,
        "nonconsensus_by_offset": noncons_by_offset,
        "ga_baseline_slots": ga_slots, "ga_baseline_errors": ga_err,
        "alt_records": alt_recs,
        "ref_sample": ref_recs[:8],
        "alt_mismatch_signatures": [[list, n] for list, n in alt_misig.most_common(6)],
        "ref_mismatch_signatures": [[list, n] for list, n in ref_misig.most_common(6)],
        "extra_records": extra_recs[:8],
    }


out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    with opener() as bam:
        out[name] = analyse(bam)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0118/evidence_deep.json", "w") as fh:
    json.dump(out, fh, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))