"""VAR0024 custom read-level views (my private copy; no shared state touched).

Derived features:
  1. Background mismatch burden: NM / md-tag mismatch count distribution of REF
     reads in tumor and normal, so alt-read NM can be judged against the local
     background rather than in isolation.
  2. For each tumor alt read: number and relative positions of other mismatches
     (from the MD tag where present), so I can see if alt reads are locally
     mangled (mismatch cluster) vs clean.
  3. Homopolymer / sequence context around the locus from the reference via
     pysam.get_sequence (from the BAM's own reference/MD, no external files).
  4. Neighbor scan: alt-support at +-5 bp around the locus in tumor and normal,
     to catch a neighboring miscall or a local artifact zone.
"""
import sys, json, statistics
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr11", 132405477, "A", "T"
POS0 = POS - 1  # 0-based


def profile_sample(handle, name):
    out = {"sample": name, "ref_reads": [], "alt_reads": [], "other": []}
    refseq_ctx = None
    for p in handle.pileup(CHROM, POS0 - 5, POS0 + 6, truncate=True, stepper="samtools",
                           min_base_quality=0, max_depth=10000):
        if p.reference_pos != POS0:
            continue
        for r in p.pileups:
            aln = r.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if r.is_refskip or r.is_del:
                out["other"].append({"sample": name, "kind": "del/refskip"})
                continue
            bq = aln.query_qualities[r.query_position]
            base = aln.query_sequence[r.query_position]
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            # count mismatches from MD tag
            md_mism = None
            if aln.has_tag("MD"):
                md = aln.get_tag("MD")
                import re
                md_mism = sum(int(x) if x.isdigit() else 0 for x in re.findall(r"[ACGTNacgtn]+", str(md)))
            rec = {"base": base, "bq": int(bq), "mapq": int(aln.mapping_quality),
                   "strand": "-" if aln.is_reverse else "+", "nm": nm, "md_mism": md_mism,
                   "ref_start": int(aln.reference_start) + 1,
                   "qpos": int(r.query_position),
                   "read_len": len(aln.query_sequence),
                   "end_dist": min(r.query_position, len(aln.query_sequence) - 1 - r.query_position)}
            if base == ALT:
                # positions of other mismatches vs read start, from MD walk
                rec["mismatch_positions"] = None
                out["alt_reads"].append(rec)
            elif base == REF:
                out["ref_reads"].append(rec)
            else:
                rec2 = dict(rec); rec2["kind"] = "other_base"
                out["other"].append(rec2)
        # reference base from MD-free path: take consensus of ref reads
    # local context: consensus base at each nearby offset
    ctx = {}
    for p in handle.pileup(CHROM, POS0 - 5, POS0 + 6, truncate=True, stepper="samtools",
                           min_base_quality=0, max_depth=10000):
        if POS0 - 5 <= p.reference_pos <= POS0 + 5:
            from collections import Counter
            bases = Counter()
            for r in p.pileups:
                a = r.alignment
                if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or r.is_del or r.is_refskip:
                    continue
                bases[a.query_sequence[r.query_position]] += 1
            ctx[str(p.reference_pos - POS0)] = dict(bases)
    out["neighbor_context_counts"] = ctx
    return out


def summarize(name, prof):
    refs, alts = prof["ref_reads"], prof["alt_reads"]
    summ = {
        "sample": name,
        "n_ref": len(refs), "n_alt": len(alts),
        "ref_nm_median": statistics.median([r["nm"] for r in refs if r["nm"] is not None]) if any(r["nm"] is not None for r in refs) else None,
        "ref_nm_values": sorted(r["nm"] for r in refs if r["nm"] is not None),
        "ref_md_mism_median": (statistics.median([r["md_mism"] for r in refs if r["md_mism"] is not None]) if any(r["md_mism"] is not None for r in refs) else None),
        "alt_nm_list": [r["nm"] for r in alts],
        "alt_md_mism_list": [r["md_mism"] for r in alts],
        "alt_qpos_frac_of_len": [round(r["qpos"] / max(1, r["read_len"]), 2) for r in alts],
        "alt_detail": alts,
        "ref_bq_median": statistics.median([r["bq"] for r in refs]) if refs else None,
    }
    return summ


def main():
    result = {"variant_id": "VAR0024", "locus": f"{CHROM}:{POS} {REF}>{ALT}"}
    t = profile_sample(open_tumor(), "tumor")
    n = profile_sample(open_normal(), "normal")
    result["tumor"] = summarize("tumor", t)
    result["normal"] = summarize("normal", n)
    result["tumor_neighbors"] = t["neighbor_context_counts"]
    result["normal_neighbors"] = n["neighbor_context_counts"]
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0024/evidence_custom.json", "w") as f:
        json.dump(result, f, indent=2)
    # compact console view
    for s in (result["tumor"], result["normal"]):
        print(f"== {s['sample']}: ref={s['n_ref']} alt={s['n_alt']}")
        print("   ref NM:", s["ref_nm_values"])
        print("   ref MD-mismatch median:", s["ref_md_mism_median"], " ref BQ median:", s["ref_bq_median"])
        print("   alt NM:", s["alt_nm_list"], " alt MD-mism:", s["alt_md_mism_list"])
        print("   alt qpos/len:", s["alt_qpos_frac_of_len"])
    print("tumor neighbor counts:", result["tumor_neighbors"])
    print("normal neighbor counts:", result["normal_neighbors"])


if __name__ == "__main__":
    main()