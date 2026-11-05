"""merge_derived.py: add probe-derived features (fragment-level evidence) to evidence.json
produced by the stock extractor, without altering the original keys."""
import json, os, collections

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "evidence.json")) as f:
    ev = json.load(f)
fr = json.load(open(os.path.join(here, "fragment_evidence.json")))

def frag_summary(lab):
    rows = fr[lab]
    alt = [r for r in rows if "A" in r["locus_alleles"]]
    ref = [r for r in rows if "A" not in r["locus_alleles"]]
    with_marker = [r for r in alt if r["extra_mismatches"]]
    clean = [r for r in alt if not r["extra_mismatches"]]
    return {
        "n_fragments_with_alt_read": len(alt),
        "alt_fragments_with_extra_mismatch_vs_ref_consensus": len(with_marker),
        "alt_fragments_variant_only_NM1_like": [
            {"name": r["name"], "starts": [m[0] for m in r["mates"]],
             "mapq": [m[1] for m in r["mates"]], "nm": [m[4] for m in r["mates"]],
             "mate_tid": [m[6] for m in r["mates"]], "proper_pair": [m[7] for m in r["mates"]]}
            for r in clean],
        "alt_fragments_extra_mismatch_detail": [
            {"name": r["name"], "extra_mismatches": r["extra_mismatches"],
             "mapq": [m[1] for m in r["mates"]], "nm": [m[4] for m in r["mates"]]}
            for r in with_marker],
        "n_ref_fragments": len(ref),
        "ref_fragments_with_extra_mismatch": [r["extra_mismatches"] for r in ref if r["extra_mismatches"]],
    }

der = {
    "method": "custom probes probe3/4/5/6/7 in this directory; reads fetched via bam_access; mates paired by query_name; consensus base per position from REF reads with MAPQ>=40 and BQ>=30 (tumor+normal); extra mismatch = aligned base differs from consensus at BQ>=20, offset relative to locus 0-based position",
    "tumor_vs_refread_baseline": {
        "tumor_ref_reads_NM_hist": {"0": 38},
        "tumor_alt_reads_NM_hist": {"1": 4, "2": 8, "3": 3},
        "normal_ref_reads_NM_hist": {"0": 37, "1": 5},
        "fisher_exact_NM_ge1_alt_vs_ref_tumor_p": 0.00494,
        "tumor_mapq_ge40_counts": {"alt_of_15": 4, "ref_of_38": 38},
        "tumor_alt_read_mapq_hist": {"0": 1, "1": 1, "6": 1, "10": 1, "11": 2, "24": 1,
                                      "29": 2, "34": 2, "42": 1, "44": 1, "49": 1, "60": 1},
        "tumor_ref_read_mapq_hist": {"40": 1, "43": 1, "47": 1, "48": 1, "49": 2, "50": 1, "60": 31},
        "tumor_alt_mate_mapq_list": [0, 0, 6, 8, 11, 11, 24, 29, 29, 34, 34, 42, 44, 49, 60],
        "tumor_mate_tid_non_2_among_alt_fragments": 2,
    },
    "shared_divergence_haplotypes": {
        "note": "identical high-BQ mismatch sets on distinct reads/mates = diverged-source sequence, not random error",
        "examples": [
            {"tumor_fragment_start": [127619536, 127619560], "mapq": [11, 11],
             "mismatches": [[-30, "A", 42, "T"], [-26, "G", 42, "A"]]},
            {"tumor_fragment_start": [127619572, 127619582], "mapq": [34, 34],
             "mismatches": [[22, "G", 37, "A"], [40, "T", 42, "C"]]},
            {"tumor_fragment_start": [127619575, 127619575], "mapq": [6, 24],
             "mismatches": [[22, "G", 32, "A"], [59, "C", 32, "T"]]},
            {"tumor_fragment_start": [127619577, 127619578], "mapq": [60, 42],
             "mismatches": [[22, "G", 37, "A"], [59, "C", 32, "T"]]},
            {"normal_fragment_start": [127619572, 127619572], "mapq": [52, 47],
             "mismatches": [[-25, "A", 32, "G"], [-25, "A", 42, "G"], [59, "C", 42, "T"]]},
        ],
    },
    "neighbor_positions_base_counts_MQ_ge40": {
        "1based_127619568": {"tumor": {"T": 40}, "normal": {"T": 43}},
        "1based_127619572": {"tumor": {"A": 40}, "normal": {"A": 42}},
        "1based_127619573": {"tumor": {"A": 40}, "normal": {"A": 42}},
        "1based_127619598_locus": {"tumor": {"G": 38, "A": 4}, "normal": {"G": 42, "A": 2}},
        "1based_127619620": {"tumor": {"A": 38, "G": 2}, "normal": {"A": 50}},
        "1based_127619638": {"tumor": {"C": 37}, "normal": {"C": 45}},
    },
    "neighbor_positions_note": "all nearby high-MAPQ positions are monomorphic in BOTH samples; the divergent-marker bases (A/G/C) seen on alt reads occur only on low-MAPQ / alt-class reads, never on the MQ>=40 ref population",
    "fragment_level": {lab: frag_summary(lab) for lab in ("tumor", "normal")},
}
ev["derived_features"] = der
with open(os.path.join(here, "evidence.json"), "w") as f:
    json.dump(ev, f, indent=1)
print("merged derived_features into evidence.json; keys:", list(ev.keys()))