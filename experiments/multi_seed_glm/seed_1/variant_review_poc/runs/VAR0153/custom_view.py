#!/usr/bin/env python3
"""Custom read-level view for VAR0153 (chr4:69221313 C>G).
Adds: per-base composition in a +/-10bp window, alt-fragment grouping,
per-alt-read mismatches elsewhere in the read (context noise), and
read-length / fragment info for the two end-near reads.
"""
import sys, json, collections
SCR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
if SCR not in sys.path:
    sys.path.insert(0, SCR)
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr4", 69221312  # 0-based
REF, ALT = "C", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0153/custom_features.json"

def window_profile(sam, label):
    win = 10
    base_counts = collections.Counter()
    mismatch_sites = collections.Counter()   # per-offset non-ref mismatches vs reference-pileup consensus (approx: use ref base at each offset from majority)
    # first pass: consensus across window
    cols = {}
    frags = {}
    for r in sam.fetch(CHROM, POS0 - win, POS0 + win + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qual = r.query_qualities
        for p in range(max(POS0 - win, r.reference_start), min(POS0 + win + 1, r.reference_end or r.reference_start)):
            off = p - r.reference_start
            b = seq[off]
            base_counts[(p, b)] += 1
            cols.setdefault(p, collections.Counter())[b] += 1
        if r.reference_start <= POS0 <= (r.reference_end or 0) - 1:
            key = (r.query_name)
            frags.setdefault(key, []).append(r)

    consensus = {p: c.most_common(1)[0][0] for p, c in cols.items()}
    alt_reads_extra_mismatch = []
    alt_frag_names = []
    for name, reads in frags.items():
        for r in reads:
            seq = r.query_sequence
            qpos = POS0 - r.reference_start
            if qpos < 0 or qpos >= len(seq):
                continue
            if seq[qpos] == ALT:
                alt_frag_names.append(name)
                extra = []
                for p in range(max(POS0 - 30, r.reference_start), min(POS0 + 30, r.reference_end or 0)):
                    off = p - r.reference_start
                    if seq[off] != consensus.get(p, "N") and p != POS0:
                        extra.append({"pos": p, "base": seq[off], "consensus": consensus.get(p),
                                      "bq": int(qual[off]) if qual is not None else None})
                alt_reads_extra_mismatch.append({"frag": name, "strand": "-" if r.is_reverse else "+",
                                                 "read_length": r.infer_read_length(),
                                                 "is_read1": r.is_read1, "is_read2": r.is_read2,
                                                 "extra_mismatch_30bp": extra})
    profile = []
    for p in sorted(cols):
        c = cols[p]
        profile.append({"pos": p + 1, "consensus": consensus[p], "alt_base_count": c.get(ALT, 0),
                        "depth": sum(c.values()),
                        "counts": dict(c)})
    return {"sample": label, "alt_frag_count_distinct_names": len(set(alt_frag_names)),
            "alt_frag_names": sorted(set(alt_frag_names)),
            "alt_reads_detail": alt_reads_extra_mismatch,
            "window_profile": profile}

res = [window_profile(open_tumor(), "tumor"), window_profile(open_normal(), "normal")]
with open(OUT, "w") as f:
    json.dump({"chr": CHROM, "pos_1based": POS0 + 1, "ref": REF, "alt": ALT, "samples": res}, f, indent=1)
print("wrote", OUT)
for s in res:
    alt_cols = sorted([p["pos"] for p in s["window_profile"] if p["alt_base_count"] > 0])
    print(s["sample"], "distinct alt fragments:", s["alt_frag_count_distinct_names"],
          "| positions in +/-10bp window with ALT base (non 69221313):", [x for x in alt_cols if x != POS0 + 1])
    print(s["sample"], "extra mismatches on alt reads:", [d["extra_mismatch_30bp"] for d in s["alt_reads_detail"]])
    print(s["sample"], "alt read lengths:", sorted(set(d["read_length"] for d in s["alt_reads_detail"])),
          "| frag read1/read2 grouping:", [(d["frag"], d["is_read1"], d["is_read2"]) for d in s["alt_reads_detail"]])