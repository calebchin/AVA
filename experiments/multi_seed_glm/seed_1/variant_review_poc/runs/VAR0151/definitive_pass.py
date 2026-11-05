"""VAR0151 definitive per-read pass (correct pair convention).

Verified convention in this pysam build: get_aligned_pairs() yields
(query_index, reference_pos) tuples, reference_pos absolute. So the locus
query index is found by matching the tuple's second element == ZPOS.

For every primary, non-duplicate read covering chr20:4536761 (0-based), this
records the IGV-style unfiltered base call at the locus (base + BQ), and the
per-read window profile at locus -+15bp along the reference, flagging every
position that disagrees with the window consensus.
"""
import json
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr20", 4536762, "C", "A"
ZPOS = POS - 1
WIN = 15

OUT, ALTW, MMC = {}, {}, {}

for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = []
    for r in bam.fetch(CHROM, ZPOS, ZPOS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        base = bq = None
        w = []
        for a, b in r.get_aligned_pairs():
            if b is None:
                continue
            if abs(b - ZPOS) <= WIN:
                w.append({"pos": b + 1, "d": b - ZPOS,
                          "base": r.query_sequence[a].upper() if a is not None else None,
                          "bq": int(r.query_qualities[a]) if a is not None else None})
            if b == ZPOS:
                if a is not None:
                    base, bq = r.query_sequence[a].upper(), int(r.query_qualities[a])
                else:
                    base, bq = "DEL", 0
        if base is None:
            continue
        reads.append({
            "qname": r.query_name, "base": base, "bq": bq,
            "strand": "-" if r.is_reverse else "+", "read1": r.is_read1,
            "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "ref_start": r.reference_start + 1,
            "alen": r.query_alignment_length,
            "window": w,
        })
    bam.close()
    counts = Counter(x["base"] for x in reads)
    per_pos = {}
    for x in reads:
        for e in x["window"]:
            if e["base"]:
                per_pos.setdefault(e["pos"], Counter())[e["base"]] += 1
    cons = {p: c.most_common(1)[0][0] for p, c in per_pos.items()}
    for x in reads:
        x["window_mismatches"] = [e for e in x["window"]
                                  if e["base"] is not None and e["base"] != cons.get(e["pos"])]
    OUT[sample] = {"primary_n": len(reads), "counts_bq0": dict(counts),
                   "window_consensus": {str(p): cons[p] for p in sorted(cons)},
                   "reads": reads}
    ALTW[sample] = [x for x in reads if x["base"] == ALT]
    MMC[sample] = [x for x in reads if x["window_mismatches"]]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0151/evidence.json") as f:
    ev = json.load(f)
ev["definitive"] = {
    "note": "pair convention (query_idx, ref_pos); primary non-dup reads; unfiltered base calls",
    "summary": {s: {"primary_n": OUT[s]["primary_n"], "counts_bq0": OUT[s]["counts_bq0"],
                    "window_consensus": OUT[s]["window_consensus"],
                    "n_alt_reads": len(ALTW[s]),
                    "n_window_mismatch_carriers": len(MMC[s])} for s in ("tumor", "normal")},
    "tumor_alt_reads": ALTW["tumor"],
    "normal_alt_reads": ALTW["normal"],
    "tumor_window_mismatch_carriers": [{k: x[k] for k in ("qname", "base", "bq", "nm", "strand", "mapq", "window_mismatches")}
                                       for x in MMC["tumor"]],
    "normal_window_mismatch_carriers": [{k: x[k] for k in ("qname", "base", "bq", "nm", "strand", "mapq", "window_mismatches")}
                                        for x in MMC["normal"]],
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0151/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)

for s in ("tumor", "normal"):
    d = ev["definitive"]["summary"][s]
    print(f"== {s}: primary_n={d['primary_n']} counts={d['counts_bq0']} alt_reads={d['n_alt_reads']} mm_carriers={d['n_window_mismatch_carriers']}")
    print("   consensus:", d["window_consensus"])
print("\n--- TUMOR alt reads ---")
for x in ALTW["tumor"]:
    print(x["qname"], "bq", x["bq"], "strand", x["strand"], "read1", x["read1"], "nm", x["nm"], "mapq", x["mapq"])
    for e in x["window_mismatches"]:
        print("      mm:", e)
print("--- NORMAL alt reads ---")
for x in ALTW["normal"]:
    print(x["qname"], "bq", x["bq"], "strand", x["strand"], "read1", x["read1"], "nm", x["nm"])
    for e in x["window_mismatches"]:
        print("      mm:", e)
print("--- ALL TUMOR window mismatch carriers ---")
for x in MMC["tumor"]:
    print(x["qname"], "base@locus", x["base"], "bq", x["bq"], "nm", x["nm"],
          [(e["pos"], e["base"], e["bq"]) for e in x["window_mismatches"]])