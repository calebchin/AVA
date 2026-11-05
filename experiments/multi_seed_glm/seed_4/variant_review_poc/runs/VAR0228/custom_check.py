"""Custom read-level checks for VAR0228 chr22:17037973 T>C.

Adds: mate-pair corroboration at the locus, per-read base listing around the
site, and mismatch-rate context for fwd vs rev strands (error-pattern check).
Own copy; read-only use of bam_access.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam  # noqa
from bam_access import open_tumor, open_normal

CHROM = "chr22"
POS0 = 17037973 - 1  # 0-based
REF, ALT = "T", "C"

def comp(b):
    return {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}.get(b, b)

def base_at_read_pos(read):
    """Return (base in REFERENCE orientation, bq) aligned at POS0, else None."""
    refstart = read.reference_start
    if read.reference_end is None or not (refstart <= POS0 < read.reference_end):
        return None
    pairs = read.get_aligned_pairs(matches_only=False)
    for q, r in pairs:
        if r == POS0:
            if q is None:
                return None
            base = read.query_sequence[q]
            bq = read.query_qualities[q]
            if read.is_reverse:
                base = comp(base)
            return base, bq
    return None

def survey(bam, label):
    reads = list(bam.fetch(CHROM, POS0 - 200, POS0 + 200))
    primary = [r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    rows = []
    for r in primary:
        b = base_at_read_pos(r)
        if b is None:
            continue
        base, bq = b
        # nm from tag
        nm = None
        try:
            nm = r.get_tag("NM")
        except Exception:
            nm = None
        rows.append({
            "qname": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "is_mate_here": r.is_proper_pair,
            "mapq": r.mapping_quality,
            "bq": bq,
            "base": base,
            "nm": nm,
            "end_dist": min(POS0 - r.reference_start, r.reference_end - 1 - POS0),
        })
    alt = [x for x in rows if x["base"] == ALT]
    ref = [x for x in rows if x["base"] == REF]
    other = [x for x in rows if x["base"] not in (REF, ALT)]
    # mate corroboration: group by qname; if both mates of one fragment cover locus
    from collections import defaultdict
    byname = defaultdict(list)
    for x in rows:
        byname[x["qname"]].append(x)
    both = {k: v for k, v in byname.items() if len(v) >= 2}
    frag_examples = []
    for k, v in both.items():
        frags = {"qname": k, "mates": [{kk: x[kk] for kk in ("strand", "base", "bq", "mapq", "nm")} for x in v]}
        frags["disagree"] = len({x["base"] for x in v}) > 1
        frag_examples.append(frags)
    out = {
        "label": label,
        "primary_covering": len(rows),
        "ref": len(ref), "alt": len(alt), "other": [x["base"] for x in other],
        "alt_rows": sorted(alt, key=lambda x: -x["bq"]),
        "ref_strands": {"f": sum(1 for x in ref if x["strand"] == "+"), "r": sum(1 for x in ref if x["strand"] == "-")},
        "fragments_with_both_mates": len(both),
        "mate_detail": frag_examples,
    }
    return out

results = {"tumor": survey(open_tumor(), "tumor"), "normal": survey(open_normal(), "normal")}

# window mismatch-rate context: for reads covering locus, how many mismatches do
# strand groups show in the +/-50bp window (proxy for locus-local error rate)
def window_mm(bam):
    reads = [r for r in bam.fetch(CHROM, POS0, POS0 + 1) if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    st = {"+": [], "-": []}
    for r in reads:
        if r.reference_start <= POS0 < (r.reference_end or 0):
            try:
                st["-" if r.is_reverse else "+"].append(int(r.get_tag("NM")))
            except Exception:
                pass
    def stat(v):
        if not v:
            return None
        v = sorted(v)
        return {"n": len(v), "med": v[len(v)//2], "max": v[-1], "mean": round(sum(v)/len(v), 2)}
    return {"fwd": stat(st["+"]), "rev": stat(st["-"])}

results["window_NM_by_strand"] = {"tumor": window_mm(open_tumor()), "normal": window_mm(open_normal())}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0228/custom_check.json", "w") as f:
    json.dump(results, f, indent=1, default=str)
print(json.dumps(results, indent=1, default=str))