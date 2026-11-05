"""VAR0223 custom follow-up extractor (copied conceptually from shared
extract_pileup_features.py; modified to answer specific questions):
  1. For each alt read with NM>1, where is the second mismatch and what is it?
     (Shared extra mismatch = mapping/repeat artifact; dispersed = random error.)
  2. What is the sequence context at the site (homopolymer / nearby G run) and is
     an extra mismatch shared among ALT reads vs REF reads?
  3. Reference base identity from reads (confirm ref=C) and mismatch burden
     distribution (ref NM) as a baseline.
"""
import json, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF_BASE, ALT_BASE = "chr6", 119669708, "C", "T"
zero = POS - 1
win = 120
lo, hi = zero - win, zero + win

def summarize(sample, sam):
    fetch = sam.fetch(CHROM, lo, hi)
    reads = [r for r in fetch if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped)]
    out = {"sample": sample, "alt_reads": [], "ref_reads": []}
    for r in reads:
        if r.reference_start > zero or r.reference_end <= zero + 1:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        for hp_q, hp_r in r.get_aligned_pairs(matches_only=True):
            if hp_r != zero:
                continue
            base = seq[hp_q]
            bq = int(qual[hp_q]) if qual is not None else None
            entry = {
                "qname": r.query_name[:24], "base": base, "bq": bq,
                "mapq": r.mapping_quality, "strand": "+" if not r.is_reverse else "-",
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "start": r.reference_start, "insert": r.template_length,
            }
            if base == ALT_BASE:
                entry["mismatches"] = mismatch_list(sam, r)
                out["alt_reads"].append(entry)
            elif base == REF_BASE:
                entry["mismatches"] = mismatch_list(sam, r)
                out["ref_reads"].append(entry)
    return out

def mismatch_list(sam, r):
    res = []
    for hq, hr, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
        try:
            qb = r.query_sequence[hq]
        except (TypeError, IndexError):
            continue
        if qb == rb:
            continue
        bq = int(r.query_qualities[hq]) if r.query_qualities is not None else None
        res.append({"pos": hr + 1, "ref": rb, "alt": qb, "dist_to_site": hr - zero, "bq": bq})
    return res

t = summarize("tumor", open_tumor())
n = summarize("normal", open_normal())
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0223/custom_features.json", "w") as f:
    json.dump({"tumor": t, "normal": n}, f, indent=1)

# console summary
for s in (t, n):
    print(f"== {s['sample']}: alt={len(s['alt_reads'])} ref={len(s['ref_reads'])}")
    for e in s["alt_reads"][:32]:
        print("  ALT", e["strand"], "bq", e["bq"], "nm", e["nm"], "mism", e["mismatches"])
    # mismatch profile of ref reads
    from collections import Counter
    cn = Counter(len(e["mismatches"]) for e in s["ref_reads"])
    print("  REF read NM histogram:", dict(cn))
    # shared extra mismatches among alt reads (excluding site itself)
    cnt = Counter()
    for e in s["alt_reads"]:
        for m in e["mismatches"]:
            if m["dist_to_site"] != 0:
                cnt[(m["pos"], m["ref"], m["alt"])] += 1
    print("  ALT extra-mismatch counts:", dict(cnt))
    cn2 = Counter()
    for e in s["ref_reads"]:
        for m in e["mismatches"]:
            cn2[(m["pos"], m["ref"], m["alt"])] += 1
    top = [(k, v) for k, v in cn2.most_common(6)]
    print("  REF commonest mismatches:", top)