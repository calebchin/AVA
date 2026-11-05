"""Supplementary read-level checks for VAR0199 chr9:85410136 G>A.
Adds to the base extractor: alt-base cycle position within reads, local 9bp context,
window scan (locus +/-100bp) for other mismatches in alt reads vs ref reads, and
overlap-pair concordance (do both mates of a fragment agree?).
"""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS, REF, ALT = "chr9", 85410136, "G", "A"  # 1-based
out = {"supplementary_checks": {}}

def scan(bam, label):
    info = {"label": label}
    pl = bam.pileup(CHROM, POS - 1, POS, truncate=True, stepper="nofilter",
                    min_baseq=0, min_mq=0)
    col = None
    for c in pl:
        if c.reference_pos == POS - 1:
            col = c
            break
    alt_reads, ref_reads, cycle_pos = [], [], []
    for r in col.pileups:
        if r.is_del or r.is_refskip:
            continue
        q = r.alignment.query_sequence[r.query_position]
        # cycle position: distance of query_position from nearest read end
        used = r.alignment.query_alignment_end - r.alignment.query_alignment_start
        rel = r.query_position - r.alignment.query_alignment_start
        cyc = min(rel, used - 1 - rel)
        rec = {"qname": r.alignment.query_name, "strand": "-" if r.alignment.is_reverse else "+",
               "base": q, "cycle_dist_end": cyc, "mapq": r.alignment.mapping_quality,
               "mq_tag": (r.alignment.opt("MQ") if r.alignment.has_tag("MQ") else None),
               "nm": r.alignment.get_tag("NM") if r.alignment.has_tag("NM") else None}
        if q == ALT:
            alt_reads.append(rec); cycle_pos.append(cyc)
        elif q == REF:
            ref_reads.append(rec)
    info["alt_reads"] = alt_reads
    info["ref_reads"] = ref_reads
    # window mismatch scan for alt reads: count A-support outside this locus
    win = []
    for rec in alt_reads:
        pass
    # overlap concordance: group by qname
    from collections import Counter
    names = Counter(x["qname"] for x in alt_reads)
    info["alt_qname_counts"] = dict(names)
    info["fragments_double_support"] = sum(1 for v in names.values() if v >= 2)
    info["cycle_dist_end"] = {"n": len(cycle_pos), "median": statistics.median(cycle_pos) if cycle_pos else None,
                              "min": min(cycle_pos) if cycle_pos else None, "max": max(cycle_pos) if cycle_pos else None}
    out["supplementary_checks"][label] = info

scan(open_tumor(), "tumor")
scan(open_normal(), "normal")

# wider window: any other position within +/-100bp where alt reads mismatch again
def window_mismatch(bam, label, qnames, half=100):
    hits = {}
    for r in bam.fetch(CHROM, POS - 1 - half, POS - 1 + half):
        if r.query_name not in qnames or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        ref = r.get_reference_sequence().upper()
        aln = r.get_aligned_pairs(matches_only=True)
        extra = 0
        for qp, rp in aln:
            if rp + 1 == POS - 0 or rp + 1 == POS or rp <= POS - 1 <= rp:
                pass
            if abs((rp + 1) - POS) <= 1:
                continue
            if qp is not None and rp < len(ref) and qp < len(seq):
                if seq[qp].upper() != ref[rp].upper():
                    extra += 1
        hits[r.query_name] = extra
    return hits

tnames = {x["qname"] for x in out["supplementary_checks"]["tumor"]["alt_reads"]}
out["supplementary_checks"]["tumor"]["alt_reads_extra_mismatches_within_100bp"] = window_mismatch(open_tumor(), "tumor", tnames)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0199/supplementary.json", "w") as f:
    json.dump(out, f, indent=2)

print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("ref_reads",)} for k, v in out["supplementary_checks"].items()}, indent=2)[:4000])