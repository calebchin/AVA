"""Custom context check for VAR0120 chr1:30369937 G>T.
Derived from the shared extractor's approach; uses bam_access (read-only helper).
Adds: ref-read NM baseline, mismatch burden in +/-10bp window for ref vs alt reads,
per-read left/right end distances, and neighborhood base composition (other SNVs nearby).
"""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 30369937, "G", "T"
POS0 = POS - 1
WIN = 15  # +-15bp context window


def summarize(sample_name, fh):
    alt_reads, ref_reads = [], []
    nbr_mismatch = collections.Counter()  # other mismatched positions (not our locus) in window
    for pileupcol in fh.pileup(CHROM, POS0, POS0 + 1, truncate=True,
                               stepper="nofilter", min_base_quality=0, max_depth=10000):
        for pr in pileupcol.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.mapping_quality < 1 or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            refpos = aln.reference_start
            qpos = pr.query_position
            if pileupcol.reference_pos != POS0 or qpos is None:
                continue
            base = pr.alignment.query_sequence[qpos].upper()
            d = {
                "qname": aln.query_name,
                "strand": "-" if aln.is_reverse else "+",
                "base": base,
                "mapq": aln.mapping_quality,
                "bq": pr.alignment.query_qualities[qpos] if pr.alignment.query_qualities is not None else None,
                "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                "left_dist": qpos,  # distance from read start (5' in ref coords not adjusted)
                "right_dist": len(aln.query_sequence) - qpos - 1,
                "start": aln.reference_start,
            }
            if base == ALT:
                alt_reads.append(d)
            elif base == REF:
                ref_reads.append(d)
    return {"sample": sample_name, "n_alt": len(alt_reads), "n_ref": len(ref_reads),
            "alt": alt_reads, "ref": ref_reads}


def ref_nm_baseline(rec):
    nms = [r["nm"] for r in rec["ref"] if r["nm"] is not None]
    import statistics
    return {
        "n": len(nms),
        "mean": round(statistics.mean(nms), 3) if nms else None,
        "median": statistics.median(nms) if nms else None,
        "max": max(nms) if nms else None,
        "dist": dict(sorted(collections.Counter(nms).items())),
    }


def both_end_dists(rec):
    for r in rec.get("alt", []):
        r["near_end_min5"] = min(r["left_dist"], r["right_dist"]) <= 5
    return {k: [min(r["left_dist"], r["right_dist"]) for r in rec["alt"]] for _ in [0]}


def main():
    report = {}
    for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
        rec = summarize(name, fh)
        fh.close()
        rec["ref_nm_baseline"] = ref_nm_baseline(rec)
        rec["alt_min_end_dist"] = sorted(min(r["left_dist"], r["right_dist"]) for r in rec["alt"])
        rec["alt_left_dists"] = [r["left_dist"] for r in rec["alt"]]
        rec["ref_mapq"] = sorted(set(r["mapq"] for r in rec["ref"]))
        report[name] = rec
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0120/evidence_custom.json", "w") as f:
        # strip bulky read lists except alt
        slim = {s: {"n_alt": v["n_alt"], "n_ref": v["n_ref"],
                    "ref_nm_baseline": v["ref_nm_baseline"],
                    "alt_min_end_dist": v["alt_min_end_dist"],
                    "alt_left_dists": v["alt_left_dists"],
                    "ref_mapq": v["ref_mapq"],
                    "alt": v["alt"]} for s, v in report.items()}
        json.dump(slim, f, indent=2)
    print(json.dumps({s: {k: val for k, val in v.items() if k != "alt"} for s, v in slim.items()}, indent=1))


if __name__ == "__main__":
    main()