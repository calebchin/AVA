"""Custom extra-features pass for VAR0266 (my own copy, per task instructions).
Adds: read length, alt-base position along read (frac and bp from nearest end),
ref-read NM baseline distribution, and mismatch letters among reads at the site.
Imports the shared bam_access helper read-only via path insert (not modified).
"""
import json
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")

from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr2", 187136069 - 1, "A", "C"


def summarize(bam):
    out = {"alt": [], "ref_nm": [], "ref_readlen": []}
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        refpos = r.get_reference_positions()
        i = refpos.index(POS0) if POS0 in refpos else None
        if i is None:
            continue
        base = seq[i] if seq else "N"
        bq = quals[i] if quals is not None else -1
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rd_len = r.infer_read_length() or (len(seq) if seq else -1)
        # distance of alt base from nearest read end, position along read
        if base == ALT:
            end_dist = min(i, (rd_len - 1) - i) if rd_len and rd_len > 0 else -1
            frac = i / rd_len if rd_len else -1
            out["alt"].append({
                "strand": "-" if r.is_reverse else "+", "bq": bq, "nm": nm,
                "read_len": rd_len, "index_in_read": i, "end_dist": end_dist,
                "frac_along": round(frac, 3),
                "start": r.reference_start,
            })
        else:
            out["ref_nm"].append(nm)
            out["ref_readlen"].append(rd_len)
    return out


def main():
    rep = {"locus": f"{CHROM}:{POS0 + 1} {REF}>{ALT}"}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        try:
            rep[name] = summarize(bam)
        finally:
            try:
                bam.close()
            except Exception:
                pass
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0266/extra_features.json", "w") as fh:
        json.dump(rep, fh, indent=2)
    # compact console summary
    for name in ("tumor", "normal"):
        d = rep[name]
        nms = [x for x in d["ref_nm"] if x is not None]
        lens = [x for x in d["ref_readlen"] if x]
        print(f"== {name} == alt_reads={len(d['alt'])}")
        for a in d["alt"]:
            print("   alt:", a)
        if nms:
            nms.sort()
            import statistics
            print(f"   ref NM: n={len(nms)} med={statistics.median(nms)} min={nms[0]} max={nms[-1]} frac_nm_eq1={sum(1 for x in nms if x == 1) / len(nms):.3f}")
        if lens:
            import collections
            print("   ref read lengths:", dict(collections.Counter(lens)))


if __name__ == "__main__":
    main()