#!/usr/bin/env python
"""Custom extra features for VAR0108 chr2:99761202 A>T.

Uses the shared read-only bam_access helper. Computes:
  - NM / mismatch context near the site for ALL reads at the site (tumor+normal)
  - per-read mismatch fingerprints within +/-10bp of the site (context windows)
  - fragment start positions and read-group-ish info for alt reads
  - base identity of 'other' read in normal
"""
import sys, json, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr2", 99761202, "A", "T"  # 1-based
WIN = 10


def fetch_sample(handle, label):
    reads = [r for r in handle.fetch(CHROM, POS - 301, POS + 300)
             if not r.is_unmapped]
    site_info = []
    for r in reads:
        if r.mapping_quality == 0 or r.is_duplicate:
            pass
        # pileup-less: use read.get_aligned_pairs and reference positions
        rp = POS - 1  # 0-based ref position
        base = None
        bq_at_site = None
        # find aligned pair for this ref pos
        try:
            pairs = r.get_aligned_pairs(with_seq=True)
        except Exception:
            pairs = []
        for p in pairs:
            if p[0] is not None and p[1] == rp:
                qi = p[0]
                if qi is not None:
                    base = r.query_sequence[qi].upper()
                    bq_at_site = r.query_qualities[qi]
                break
        if base is None or p is None:
            # read does not cover site
            continue
        # count mismatches vs ref in window (skip del/skip/softclip)
        mm_positions = []
        for p2 in pairs:
            qp, rp2, rbase = p2[0], p2[1], p2[2]
            if qp is None or rp2 is None or rbase is None:
                continue
            if rp2 < POS - 1 - WIN or rp2 > POS - 1 + WIN:
                continue
            qbase = r.query_sequence[qp].upper()
            rbase = rbase.upper()
            if qbase != rbase:
                mm_positions.append(rp2 + 1)  # 1-based
        site_info.append({
            "sample": label,
            "qname": r.query_name,
            "flag": r.flag,
            "base_at_site": base,
            "bq_at_site": bq_at_site,
            "mapq": r.mapping_quality,
            "strand": "-" if r.is_reverse else "+",
            "ref_start": r.reference_start + 1,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mm_window_10bp": mm_positions,
        })
    return site_info


def main():
    out = {"chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT}
    rows = []
    for opener, label in ((open_tumor, "tumor"), (open_normal, "normal")):
        rows.extend(fetch_sample(opener(), label))
    out["reads"] = rows

    tumor_alt = [r for r in rows if r["sample"] == "tumor" and r["base_at_site"] == ALT]
    tumor_ref = [r for r in rows if r["sample"] == "tumor" and r["base_at_site"] == REF]
    normal_reads = [r for r in rows if r["sample"] == "normal"]
    tumor_all_covering = [r for r in rows if r["sample"] == "tumor"]

    def nm_stats(rs):
        nms = [r["nm"] for r in rs if r["nm"] is not None]
        if not nms:
            return None
        nms.sort()
        return {"n": len(nms), "min": nms[0], "median": nms[len(nms)//2], "max": nms[-1],
                "mean": round(sum(nms)/len(nms), 2)}

    out["tumor_ref_nm"] = nm_stats(tumor_ref)
    out["tumor_alt_nm"] = nm_stats(tumor_alt)
    out["tumor_normal_site_base_counts"] = {
        "tumor": dict(collections.Counter([r["base_at_site"] for r in tumor_all_covering])),
        "normal": dict(collections.Counter([r["base_at_site"] for r in normal_reads])),
    }
    # alt read mismatch detail
    out["alt_reads_detail"] = tumor_alt
    # how many tumor ref reads have any mismatch in the window
    out["tumor_ref_reads_with_window_mm"] = sum(1 for r in tumor_ref if r["mm_window_10bp"])
    out["tumor_alt_reads_with_window_mm"] = sum(1 for r in tumor_alt if r["mm_window_10bp"])
    # fragment starts for alt reads
    out["alt_fragment_starts"] = sorted(set(r["ref_start"] for r in tumor_alt))
    # neighbor context mm across tumor (co-occurring mismatches shared by alt reads)
    out["with_path"] = os.path.realpath(sys.argv[0]) if len(sys.argv) > 0 else None

    dest = os.path.join(os.path.dirname(os.path.realpath(sys.argv[0])),
                        "custom_features.json")
    with open(dest, "w") as f:
        json.dump(out, f, indent=2)
    print("wrote", dest)

    # concise print
    print("tumor alt NM:", out["tumor_alt_nm"], " tumor ref NM:", out["tumor_ref_nm"])
    print("tumor base counts:", out["tumor_normal_site_base_counts"]["tumor"])
    print("normal base counts:", out["tumor_normal_site_base_counts"]["normal"])
    print("alt read detail:")
    for r in tumor_alt:
        print("  ", r)
    print("tumor ref reads with window mm:", out["tumor_ref_reads_with_window_mm"], "/", len(tumor_ref))
    print("tumor alt reads with window mm:", out["tumor_alt_reads_with_window_mm"], "/", len(tumor_alt))
    print("alt fragment starts:", out["alt_fragment_starts"])
    # normal reads near-site mismatch contexts
    nmm = [r for r in normal_reads if r["mm_window_10bp"]]
    print("normal reads with window mm:", len(nmm), "/", len(normal_reads))
    for r in nmm:
        print("  ", r["qname"], r["base_at_site"], r["mm_window_10bp"])


if __name__ == "__main__":
    main()