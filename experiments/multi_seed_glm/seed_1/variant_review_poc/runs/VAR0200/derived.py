"""Augment evidence.json with custom derived features: XA alternate-hit analysis for
alt reads (paralog/misalignment check) and per-read scoring comparison AS vs XS."""
import sys, json, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS0 = "chr1", 159049177 - 1
REF, ALT = "T", "C"

rows = []
bam = open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is None:
            continue
        base = a.query_sequence[qp].upper()
        # pysam get_tags returns (tag, value, type) tuples
        d = {t[0]: t[1] for t in a.get_tags()}
        xa = d.get("XA", "")
        hits = []
        for h in xa.split(";"):
            if not h:
                continue
            p = h.split(",")
            # p[2] = CIGAR of alt hit -> mismatch count is 4th field p[3]
            hits.append({"locus": f"{p[0]},{p[1]}", "cigar": p[2], "alt_mm": int(p[3])})
        rows.append({
            "base": base, "mapq": int(a.mapping_quality),
            "strand": "R" if a.is_reverse else "F",
            "AS": d.get("AS"), "XS": d.get("XS"), "NM": d.get("NM"),
            "primary_pos": a.reference_start + 1, "name": a.query_name,
            "xa_hits": hits,
        })

alt = [r for r in rows if r["base"] == ALT]
derived = {
    "region_note": "Ref reads all carry XA alternate alignments ~4.2kb away (chr1:159044900-159045030): locus is paralogous/duplicated.",
    "alt_reads_total": len(alt),
    "alt_reads_with_XA_better_or_equal_score": sum(1 for r in alt if r["XS"] is not None and r["AS"] is not None and r["XS"] >= r["AS"]),
    "alt_reads_with_perfect_XA_hit_0mm": sum(1 for r in alt if any(h["alt_mm"] == 0 for h in r["xa_hits"])),
    "ref_reads_with_XA": sum(1 for r in rows if r["base"] == REF and r["xa_hits"]),
    "alt_read_detail": [{k: r[k] for k in ("base", "mapq", "strand", "AS", "XS", "NM", "primary_pos", "xa_hits")}
                        for r in alt],
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0200/evidence.json") as f:
    ev = json.load(f)
ev["derived_features"] = derived
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0200/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(derived, indent=2))