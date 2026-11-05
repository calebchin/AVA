"""Custom checks v2 for VAR0228 chr22:17037973 T>C (no complementing: this BAM
stores sequences already in reference orientation on reverse-mapped reads)."""
import sys, json
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr22"
POS0 = 17037973 - 1
REF, ALT = "T", "C"

def covering_reads(bam):
    out = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= POS0 < (r.reference_end or 0)):
            continue
        pairs = [(q, rr) for q, rr in r.get_aligned_pairs() if rr == POS0]
        q = pairs[0][0] if pairs else None
        base = r.query_sequence[q] if (q is not None and r.query_sequence) else None
        bq = r.query_qualities[q] if (q is not None and r.query_qualities) else None
        try:
            nm = int(r.get_tag("NM"))
        except Exception:
            nm = None
        out.append({
            "qname": r.query_name,
            "read1": bool(r.is_read1),
            "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": bq, "mapq": r.mapping_quality, "nm": nm,
            "start": r.reference_start, "end": r.reference_end,
            "end_dist": min(POS0 - r.reference_start, r.reference_end - 1 - POS0),
            "mate_start": r.next_reference_start,
        })
    return out

def mate_of(bam, read):
    ms = read["mate_start"]
    if ms is None or ms < 0:
        return None
    lo, hi = ms - 5, ms + 400
    for m in bam.fetch(CHROM, max(0, lo), hi):
        if m.query_name != read["qname"] or m.is_read1 == read["read1"]:
            continue
        if m.is_secondary or m.is_supplementary:
            continue
        return m
    return None

def mate_base_at_locus(bam, read):
    """If the mate of this read also covers POS0, what base does it carry there?"""
    m = mate_of(bam, read)
    if m is None:
        return {"covers": False}
    if not (m.reference_start <= POS0 < (m.reference_end or 0)):
        return {"covers": False, "mate_mapq": m.mapping_quality,
                "mate_span": [m.reference_start, m.reference_end]}
    pairs = [(q, rr) for q, rr in m.get_aligned_pairs() if rr == POS0]
    q = pairs[0][0] if pairs else None
    base = m.query_sequence[q] if (q is not None and m.query_sequence) else None
    bq = m.query_qualities[q] if (q is not None and m.query_qualities) else None
    return {"covers": True, "base": base, "bq": bq, "mapq": m.mapping_quality,
            "mate_span": [m.reference_start, m.reference_end]}

def run(bam, label):
    rows = covering_reads(bam)
    ref = [x for x in rows if x["base"] == REF]
    alt = [x for x in rows if x["base"] == ALT]
    other = [x["base"] for x in rows if x["base"] not in (REF, ALT)]
    frag_starts_ref = len({x["start"] for x in alt})
    mate_info = []
    for a in alt:
        mi = {"qname": a["qname"], "strand": a["strand"], "bq": a["bq"], "mapq": a["mapq"],
              "nm": a["nm"], "end_dist": a["end_dist"], "start": a["start"],
              "local_seq": None}
        # pull the read's +-10bp local sequence around the variant base
        m = bam.fetch(CHROM, a["start"], a["end"])
        for mr in m:
            if mr.query_name == a["qname"] and mr.is_read1 == a["read1"] and not (mr.is_secondary or mr.is_supplementary):
                pairs = mr.get_aligned_pairs()
                for q, rr in pairs:
                    if rr == POS0 and q is not None:
                        seq = mr.query_sequence
                        # reference-oriented window: nearest aligned positions
                        win = (seq[max(0, q-10):q] + "[" + seq[q] + "]" + seq[q+1:q+11])
                        mi["local_seq"] = win
                        break
                break
        mi["mate"] = mate_base_at_locus(bam, a)
        mate_info.append(mi)
    return {
        "label": label,
        "primary_covering": len(rows),
        "ref": len(ref),
        "ref_strands": {"f": sum(1 for x in ref if x["strand"] == "+"),
                        "r": sum(1 for x in ref if x["strand"] == "-")},
        "alt": len(alt),
        "alt_strands": {"f": sum(1 for x in alt if x["strand"] == "+"),
                        "r": sum(1 for x in alt if x["strand"] == "-")},
        "other": other,
        "alt_frag_starts": frag_starts_ref,
        "alt_detail": mate_info,
    }

res = {"tumor": run(open_tumor(), "tumor"), "normal": run(open_normal(), "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0228/custom_check.json", "w") as f:
    json.dump(res, f, indent=1, default=str)
print(json.dumps(res, indent=1, default=str))