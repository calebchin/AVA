#!/usr/bin/env python
"""Auxiliary read-level views for VAR0274 chr15:61397584 G>T (my own copy; no labels)."""
import sys, os, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
open_tumor, open_normal = bam_access.open_tumor, bam_access.open_normal

CHROM, POS = "chr15", 61397584
POS0 = POS - 1
REF, ALT = "G", "T"

def end_dist(qpos, qlen):
    return min(qpos, qlen - 1 - qpos)

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            out.append(dict(base=a.query_sequence[qpos].upper(),
                            bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
                            mapq=int(a.mapping_quality),
                            rev=bool(a.is_reverse),
                            left=qpos, right=a.query_length - 1 - qpos,
                            nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                            start=int(a.reference_start), qlen=a.query_length,
                            cig=a.cigarstring))
    return out

# flanking consensus from ref reads, then per-read mismatch load nearby
def mismatches_near(bam, flank=10):
    col_lo, col_hi = POS0 - flank, POS0 + flank + 1
    rows = {r["name"]: [] for r in []}  # unused
    per_read = {}
    cons = {}
    for col in bam.pileup(CHROM, col_lo, col_hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (col_lo <= p < col_hi):
            continue
        bases = []
        rpos = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            rpos.setdefault(a.query_name, []).append((p, a.query_sequence[q].upper(),
                                                      int(a.query_qualities[q])))
            if p != POS0:
                bases.append(a.query_sequence[q].upper())
        if bases:
            cons[p] = Counter(bases).most_common(1)[0][0]
        for name, lst in rpos.items():
            per_read.setdefault(name, []).extend(lst)
    return cons, per_read

tum, nor = collect(open_tumor()), collect(open_normal())
for tag, rs in (("TUMOR", tum), ("NORMAL", nor)):
    alt = [r for r in rs if r["base"] == ALT]
    ref = [r for r in rs if r["base"] == REF]
    print(f"== {tag}: n={len(rs)} ref={len(ref)} alt={len(alt)} other={len(rs)-len(ref)-len(alt)}")
    fwd = sum(1 for r in rs if not r["rev"])
    print(f"   strand fwd={fwd} rev={len(rs)-fwd}")
    if alt:
        print("   ALT reads: bq=%s" % [r["bq"] for r in alt])
        print("   ALT left dists=%s right dists=%s (min side=%s)" % (
            sorted(r["left"] for r in alt), sorted(r["right"] for r in alt),
            sorted(r["cq"] for r in alt) if False else sorted(min(r["left"], r["right"]) for r in alt)))
        print("   ALT mapq=%s nm=%s starts=%s" % ([r["mapq"] for r in alt], [r["nm"] for r in alt],
                                                  sorted(set(r["start"] for r in alt))))
        print("   ALT rev flags=%s" % [r["rev"] for r in alt])
    # ref reads: end-dist profile overall and by strand
    m_ref = sorted(min(r["left"], r["right"]) for r in ref)
    if m_ref:
        print(f"   REF min-end-dist: median={st.median(m_ref)} <=30bp: {sum(1 for d in m_ref if d<=30)}/{len(m_ref)} <=10bp: {sum(1 for d in m_ref if d<=10)}")
        rf = [r for r in ref if not r["rev"]]
        fdist = sorted(min(r["left"], r["right"]) for r in rf)
        if fdist:
            print(f"   REF fwd-only min-end-dist: median={st.median(fdist)} <=30bp: {sum(1 for d in fdist if d<=30)}/{len(fdist)}")
    # qpos side of alt reads: on which read half?
    if alt:
        side = Counter("left" if r["left"] < r["right"] else "right/mid" for r in alt)
        print("   ALT side-of-read:", dict(side))

print("\n== local sequence context (10bp either side, consensus from all cols) ==")
cons_t, _ = mismatches_near(open_tumor())
ctx = "".join(cons_t.get(p, "?") for p in range(POS0 - 10, POS0 + 11))
print("   -10..+10 ("+REF+" at centre):", ctx, " homopolymer? runs=", max(len(s) for s in
      ctx.replace(REF.lower(), REF.lower()).split() ) if False else "")

print("\n== alt-read local mismatch load vs ref-call consensus (tumor, +-10bp) ==")
cons, per = mismatches_near(open_tumor())
alt_starts = set()
for col in open_tumor().pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        a = pr.alignment
        if (not a.is_secondary and not a.is_supplementary and not a.is_duplicate and not a.is_qcfail
                and pr.query_position is not None and a.query_sequence is not None
                and a.query_sequence[pr.query_position].upper() == ALT):
            alt_starts.add(a.query_name)
print("   alt read names:", sorted(alt_starts))
for name in sorted(alt_starts):
    lst = per.get(name, [])
    mm = [(p, b, cons.get(p)) for p, b, q in lst if cons.get(p) and b != cons[p] and p != POS0]
    lowq = [(p, b) for p, b, q in lst if p != POS0 and q < 20]
    print(f"   {name}: len={len(lst)} mism={len(mm)} mm_pos={[m[0]-POS for m in mm]} lowq={len(lowq)}")