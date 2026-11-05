"""Context check: per-strand MQ/NM distributions for ALL covering reads at the
locus, to see if reverse reads as a class are lower-MQ here (mapping context),
rather than the alt reads being special. Plus alt-allele rate by strand in a
wider window (searches for reverse-strand C-support elsewhere)."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr22"
POS0 = 17037973 - 1

def stats(v):
    if not v: return None
    v = sorted(v)
    return {"n": len(v), "med": v[len(v)//2], "min": v[0], "max": v[-1],
            "mean": round(sum(v)/len(v), 1), "mq_lt45": sum(1 for x in v if x < 45)}

def run(bam, label):
    rows = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if not (r.reference_start <= POS0 < (r.reference_end or 0)): continue
        q = next((q for q, rr in r.get_aligned_pairs() if rr == POS0), None)
        base = r.query_sequence[q] if (q is not None and r.query_sequence) else None
        try: nm = int(r.get_tag("NM"))
        except Exception: nm = None
        rows.append({"strand": "-" if r.is_reverse else "+", "base": base,
                     "mq": r.mapping_quality, "nm": nm, "start": r.reference_start})
    out = {}
    for s in ("+", "-"):
        g = [x for x in rows if x["strand"] == s]
        out[s] = {"n": len(g),
                  "mq": stats([x["mq"] for x in g]),
                  "nm": stats([x["nm"] for x in g]),
                  "lowmq_bases": [x["mq"] for x in g if x["mq"] < 45 and x["base"] != "T"]}
        out[s]["bases_lowmq"] = [(x["base"], x["mq"], x["nm"]) for x in g if x["mq"] < 45]
    # wider window: reads with C at this locus found within +-200bp
    win = 0
    for r in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        win += 1
    out["total_primary_in_400bp_window"] = win
    return out

res = {"tumor": run(open_tumor(), "tumor"), "normal": run(open_normal(), "normal")}
print(json.dumps(res, indent=1))