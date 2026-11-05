#!/usr/bin/env python
"""Window scan: look for OTHER low-VAF strand-locked mismatches near VAR0218.
Rationale: FFPE/damage and context-error artifacts produce a *population* of
strand-restricted A>G-on-forward / C>T-on-forward low-VAF mismatches across many
loci, while a true SNV is isolated. Consensus base estimated from pileup itself.
"""
import os, sys, json
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 17845756
W = 500
POS0 = POS1 - 1
BQMIN = 20          # count only decent-quality bases for mismatch scan
MINCONS = 0.7       # consensus fraction threshold
OUT = {}

def scan(bam, tag, out):
    mismatches = []          # per (pos, base) strand-locked mismatch events
    pair_counts = defaultdict(lambda: [0, 0])   # (cons,obs,fwd?) -> [count]
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        p = col.reference_pos
        if p < POS0 - W or p > POS0 + W:
            continue
        tally = defaultdict(list)   # base -> [(bq, fwd)]
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            bq = int(a.query_qualities[qp]) if a.query_qualities else 0
            if bq < BQMIN:
                continue
            tally[a.query_sequence[qp].upper()].append((bq, not a.is_reverse))
        total = sum(len(v) for v in tally.values())
        if total < 8:
            continue
        cons, obs = max(tally.items(), key=lambda kv: len(kv[1]))
        if len(obs) / total < MINCONS:
            continue
        for base, lst in tally.items():
            if base == cons:
                continue
            fwd = sum(1 for _, f in lst if f)
            rev = len(lst) - fwd
            pair_counts[(cons, base, "F" if fwd >= rev else "R")][0] += len(lst)
            if len(lst) >= 2:
                mismatches.append(dict(pos=p + 1, ref=cons, obs=base, n=len(lst),
                                       fwd=fwd, rev=rev,
                                       bq_med=sorted(b for b, _ in lst)[len(lst) // 2]))
    out[tag] = {
        "strand_locked_mismatch_events_n2": sorted(mismatches, key=lambda d: -d["n"])[:40],
        "n_events": len(mismatches),
        "pair_summary": {f"{c}>{b}@{s}": v[0] for (c, b, s), v in sorted(pair_counts.items())},
    }

t = bam_access.open_tumor()
scan(t, "tumor", OUT)
t.close()
n = bam_access.open_normal()
scan(n, "normal", OUT)
n.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_ext3.json"), "w") as fh:
    json.dump(OUT, fh, indent=2)
print(json.dumps(OUT, indent=2))