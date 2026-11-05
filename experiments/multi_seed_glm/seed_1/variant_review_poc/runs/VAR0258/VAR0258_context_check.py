"""Custom context check for VAR0258 (chr2:205905834 C>G).

Extends the shared extractor with a local-window view: per-position mismatch
fractions in +/-10bp in tumor and normal, so we can tell whether the alt base
sits inside a localized misalignment/sequencing-error hotspot, plus fragment
co-counting (mate support check).
"""
import sys
import json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")

from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr2"
POS = 205905834  # 1-based
REF = "C"
ALT = "G"
WINDOW = 10
REF_STARTS_ALT = [205905693, 205905748, 205905798, 205905804, 205905820]


def window_pileup(fh):
    counter = {p: Counter() for p in range(POS - WINDOW, POS + WINDOW + 1)}
    depth = Counter()
    for col in fh.pileup(CHROM, POS - 1 - WINDOW, POS - 1 + WINDOW + 1,
                         truncate=False, stepper="nofilter",
                         min_base_quality=0, min_mapping_quality=0):
        p = col.reference_pos + 1
        if p not in counter:
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            bq = r.alignment.query_qualities[r.query_position]
            base = r.alignment.query_sequence[r.query_position]
            counter[p][base] += 1
            depth[p] += 1
    return counter, depth


def summarize(label, fh):
    counter, depth = window_pileup(fh)
    rows = []
    for p in sorted(counter):
        tot = depth[p]
        rows.append({
            "pos_1based": p,
            "depth": tot,
            "G": counter[p].get("G", 0),
            "other_mismatch": sum(v for b, v in counter[p].items()
                                  if b not in (REF,)) - counter[p].get("G", 0),
            "g_frac": round(counter[p].get("G", 0) / tot, 4) if tot else 0.0,
        })
    return rows, depth


def mate_check():
    """Do alt-read fragments have mates also carrying the alt (independent molecule check)?"""
    out = []
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        fh = opener()
        idx = {}
        # collect reads spanning the locus; group by fragment name and check both mates
        span = {}
        for r in fh.fetch(CHROM, POS - 1, POS):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            if r.reference_start > POS - 1 or r.reference_end <= POS - 1:
                continue
            qpos = r.get_reference_positions(full_length=False)
            # find query index for POS
            qi = None
            for qp, refp in r.get_aligned_pairs(matches_only=True):
                if refp == POS - 1:
                    qi = qp
                    break
            if qi is None:
                continue
            base = r.query_sequence[qi]
            bq = r.query_qualities[qi]
            span.setdefault(r.query_name, []).append((base, bq, r.is_reverse, r.is_read1))
        fh.close()
        frag_alt = [v for k, v in span.items() if any(b == ALT and q >= 30 for b, q, _, _ in v)]
        frag_any = sorted(span.keys())
        out.append({
            "sample": label,
            "fragments_spanning_site": len(span),
            "fragments_with_alt_base": len(frag_alt),
            "alt_fragments_detail": [
                {"qname": None, "mates": [(b, q, ("rev" if rv else "fwd"), ("r1" if r1 else "r2")) for b, q, rv, r1 in v]}
                for v in frag_alt[:10]
            ],
        })
    return out


def main():
    report = {"variant_id": "VAR0258", "locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        fh = opener()
        rows, _ = summarize(label, fh)
        fh.close()
        report[label + "_window"] = rows
    report["fragment_check"] = mate_check()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0258/context_check.json", "w") as f:
        json.dump(report, f, indent=2)
    for label in ("tumor", "normal"):
        print(f"--- {label} window ---")
        for r in report[label + "_window"]:
            print(f"pos={r['pos_1based']} depth={r['depth']} G={r['G']} other_mismatch={r['other_mismatch']} g_frac={r['g_frac']}")
    for fr in report["fragment_check"]:
        print(fr["sample"], "fragments:", fr["fragments_spanning_site"],
              "with_alt:", fr["fragments_with_alt_base"])
        for d in fr["alt_fragments_detail"]:
            print("   ", d["mates"])


if __name__ == "__main__":
    main()