"""VAR0112 supplementary local-context check (own copy; window pileup + read detail).

Adds to the base extractor:
  - base composition and noise across +/-30bp flanking the locus, in tumor and normal
  - alt-read read lengths and number of distinct mismatches per alt read
  - neighbor SNV context (other loci with alt support within 60bp, tumor)  (extra summary only)
  - normal alt evidence at the locus using a lower threshold (any base != ref with BQ>=15)
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr7", 154536114  # 1-based
P0 = POS - 1                    # 0-based
WIN = 30


def window_counts(bam, label, out):
    counts = [collections.Counter() for _ in range(2 * WIN + 1)]
    nreads = 0
    for pct in bam.fetch(CHROM, P0 - WIN, P0 + WIN + 1):
        if pct.is_duplicate or pct.is_secondary or pct.is_supplementary or pct.is_unmapped:
            continue
        nreads += 1
        for qpos, rpos in pct.get_aligned_pairs(matches_only=True):
            off = rpos - (P0 - WIN)
            if 0 <= off <= 2 * WIN:
                q = pct.query_qualities[qpos] if pct.query_qualities else 0
                if q >= 15:
                    counts[off][pct.query_sequence[qpos]] += 1
    summary = {}
    for off, c in enumerate(counts):
        total = sum(c.values())
        best = c.most_common(1)[0] if c else ("", 0)
        summary[off - WIN] = {"n": total, "consensus": best[0], "second": [(b, n) for b, n in c.most_common(3)[1:]]}
    out[label] = {"reads": nreads,
                  "locus": {"total": summary[0]["n"], "consensus": summary[0]["consensus"], "second": summary[0]["second"]},
                  "nonconsensus_positions": [{"offset": k, **summary[k]} for k in sorted(summary)
                                             if summary[k]["n"] >= 10 and (len(summary[k]["second"]) and summary[k]["second"][0][1] >= 5)]}


def read_detail(bam, label, out):
    rows = []
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        call = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == P0:
                call.append((r.query_sequence[qpos], r.query_qualities[qpos]))
        alt_here = bool(call and call[0][0] == "G" and call[0][1] >= 15)
        if not alt_here:
            continue
        mism = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            refb = bam.pileup(CHROM, rpos, rpos + 1, truncate=True, stepper="nofilter")
            # simpler: count query bases that differ from the query itself is hard without ref seq;
            # use NM tag instead
            break
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rows.append({"strand": "+" if not r.is_reverse else "-",
                     "len": r.query_length,
                     "bq": call[0][1],
                     "nm": nm,
                     "inferred_pos": None})
    out[label] = {"n_alt_reads": len(rows),
                  "lens": sorted(set(x["len"] for x in rows)),
                  "nm_hist": collections.Counter(x["nm"] for x in rows)}


out = {"chrom": CHROM, "pos": POS}
tb, nb = open_tumor(), open_normal()
window_counts(tb, "tumor", out)
window_counts(nb, "normal", out)
read_detail(tb, "tumor_alt_read_detail", out)
read_detail(nb, "normal_alt_read_detail", out)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_check.json"), "w") as f:
    json.dump(out, f, indent=1, default=lambda o: dict(o))
print(json.dumps(out, indent=1, default=lambda o: sorted(o.items())))