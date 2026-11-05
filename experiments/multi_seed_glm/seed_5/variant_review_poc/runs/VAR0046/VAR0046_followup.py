#!/usr/bin/env python
"""VAR0046 focused follow-up: locate the second mismatch in NM=2 alt reads; verify window mismatches of alt reads."""
import json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 42794969

bt = bam_access.open_tumor()
rows = []
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.query_sequence is None:
            continue
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        rows.append((pr.query_position, a))
bt.close()

out = []
for qpos, a in rows:
    nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
    if nm is None:
        nm = 0
    # aligned pairs with reference, limited to +/-20bp
    mism = []
    for qp, rp in a.get_aligned_pairs():
        if qp is None or rp is None:
            continue
        if abs(rp - POS0) > 20:
            continue
        if qp >= len(a.query_sequence) or rp < 0 or rp >= 42794538 or rp > 42795400:
            pass
        mism.append(dict(qp=qp, rp=rp + 1, base=a.query_sequence[qp].upper(),
                         bq=(int(a.query_qualities[qp]) if a.query_qualities else None)))
    b0 = a.query_sequence[qpos].upper()
    out.append(dict(base=b0, nm=nm, is_rev=a.is_reverse, qlen=a.query_length,
                    qpos=qpos, ref_start=a.reference_start,
                    window_bases=mism))
    if len(out) > 200:
        break

# print per-read info for all reads, flagging NM>=2 and non-top-base positions
# derive consensus (top base) per window position across all reads
from collections import Counter, defaultdict
cons = defaultdict(Counter)
for rec in out:
    for m in rec["window_bases"]:
        cons[m["rp"]][m["base"]] += 1
print("window depth/top (non-top only):")
for rp in sorted(cons):
    c = cons[rp]
    tot = sum(c.values())
    base, n = c.most_common(1)[0]
    if tot - n > 0:
        print(f"  pos {rp}: top={base} {n}/{tot} others={dict(c)}")
print()
alt = [r for r in out if r["base"] == "C"]
ref = [r for r in out if r["base"] == "T"]
print(f"alt reads={len(alt)} ref reads={len(ref)}")
for rec in alt:
    dev = {m["rp"]: (m["base"], m["bq"]) for m in rec["window_bases"]}
    top_pos = cons
    off = []
    for rp, c in cons.items():
        expected = c.most_common(1)[0][0]
        if dev.get(rp) and dev[rp][0] != expected:
            off.append((rp, dev[rp][0], dev[rp][1]))
    print(f"  alt read start={rec['ref_start']} qlen={rec['qlen']} qpos={rec['qpos']} "
          f"strand={'-' if rec['is_rev'] else '+'} nm={rec['nm']} offconsensus(nearpos)={off}")