"""Custom checks for VAR0120 chr1:30369937 G>T (my own copy, not the shared script).

Windowed (fetch chr1:30369877-30369997 only) checks:
1. Confirm the single mismatch (NM=1) in each alt read is exactly at the variant base,
   ruling out an offset mismatch (alignment shift / nearby indel artifact).
2. Depth profile across a +/-60bp window for copy-number/deletion signatures at the pileup.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 30369937           # 1-based
POS0 = POS - 1           # 0-based
LO, HI = POS0 - 60, POS0 + 60   # 0-based, half-open fetch region

def scan(sample, handle):
    print(f"--- {sample.upper()} ---")
    base_at_site = collections.Counter()
    alt_details = []
    depth = collections.Counter()
    for r in handle.fetch("chr1", LO, HI):
        if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        qpos_var = None
        for q, rp in r.get_aligned_pairs():
            if rp == POS0 and q is not None:
                qpos_var = q
            if rp is not None and q is not None:
                depth[rp] += 1
        if qpos_var is None:
            # variant falls in a deletion for this read
            base_at_site["del/skip"] += 1
            continue
        base = r.query_sequence[qpos_var]
        bq = r.query_qualities[qpos_var]
        base_at_site[base] += 1
        if base == "T":
            ldist = POS0 - r.reference_start
            rdist = r.reference_end - POS0 - 1
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            soft = r.query_sequence[:r.query_alignment_start].count("") if False else (r.cigartuples and sum(c for c, n in [(l[0], l[1]) for l in r.cigartuples] if c == 4) if False else sum(n for op, n in r.cigartuples or [] if op == 4))
            alt_details.append({
                "strand": "+" if not r.is_reverse else "-",
                "bq": bq, "NM": nm, "softclip": soft,
                "end_dist": min(ldist, rdist),
                "start": r.reference_start + 1,
                "mq": r.mapping_quality,
                "n_cigar_ops": len(r.cigartuples or []),
            })
    print("base counts at variant site (MQ>=20 primary spanning reads):"
          , dict(base_at_site))
    print("alt reads:", len(alt_details))
    for d in sorted(alt_details, key=lambda x: x["start"]):
        print("  ", d)
    print("depth window (1-based pos:depth) every base containing variant +/-10bp:")
    print({p + 1: depth[p] for p in sorted(depth) if POS0 - 12 <= p <= POS0 + 12})

for name, h in (("tumor", open_tumor()), ("normal", open_normal())):
    scan(name, h)
    h.close()