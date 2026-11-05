#!/usr/bin/env python
"""Baseline comparison: end-proximity and strand among REF reads vs ALT reads at
chr20:18276466 in tumor (VAR0067), plus Fisher tests computed on the spot."""
import sys, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr20", 18276465
REF, ALT = "G", "C"

def base_at(a, pos0):
    if not a.query_sequence or a.cigartuples is None:
        return None
    rp, qoff = a.reference_start, 0
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            if rp <= pos0 < rp + ln:
                return a.query_sequence[qoff + pos0 - rp].upper()
            qoff += ln; rp += ln
        elif op == 1: qoff += ln
        elif op == 4: qoff += ln
        elif op in (2, 3): rp += ln
    return None

tb = bam_access.open_tumor()
recs = []
for a in tb.fetch(CHROM, POS0, POS0 + 1):
    if a.is_unmapped or a.is_secondary or a.is_supplementary:
        continue
    b = base_at(a, POS0)
    if b not in (REF, ALT):
        continue
    qs = a.query_sequence
    rp, qoff, qq = a.reference_start, 0, None
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            if rp <= POS0 < rp + ln:
                qq = qoff + (POS0 - rp)
                break
            qoff += ln; rp += ln
        elif op == 1: qoff += ln
        elif op == 4: qoff += ln
        elif op in (2, 3): rp += ln
    if qq is None: continue
    qlen = a.query_length or len(qs)
    ldist, rdist = qq, qlen - 1 - qq
    # distance from the SEQUENCED 5' end (rev reads: right side is 5')
    seq5dist, seq3dist = (rdist, ldist) if a.is_reverse else (ldist, rdist)
    try: nm = int(a.get_tag("NM"))
    except KeyError: nm = None
    recs.append(dict(base=b, rev=bool(a.is_reverse), dup=bool(a.is_duplicate),
                     mapq=int(a.mapping_quality), nm=nm,
                     ldist=ldist, rdist=rdist,
                     min_end=min(ldist, rdist),
                     seq5dist=seq5dist, seq3dist=seq3dist,
                     name=a.query_name))
tb.close()

alt = [r for r in recs if r["base"] == ALT and not r["dup"]]
ref = [r for r in recs if r["base"] == REF and not r["dup"]]

def frac_near(rows, key, thr):
    n = sum(1 for r in rows if min(r["ldist"], r["rdist"]) <= thr) if key == "both" else \
        sum(1 for r in rows if (r["seq5dist"] <= thr or r["seq3dist"] <= thr))
    return n, len(rows)

print("primary non-dup: ref n=%d, alt n=%d" % (len(ref), len(alt)))
print("alt reads (min end dist, strand, dist5/3-of-sequenced-read):")
for r in alt:
    print("  ", r["name"], "rev=%s" % r["rev"], "ld=%d rd=%d" % (r["ldist"], r["rdist"]),
          "seq5=%d seq3=%d" % (r["seq5dist"], r["seq3dist"]), "nm=%s" % r["nm"], "mapq=%d" % r["mapq"])
for thr in (5, 10, 15, 20, 30):
    ar = sum(1 for r in alt if min(r["ldist"], r["rdist"]) <= thr)
    rr = sum(1 for r in ref if min(r["ldist"], r["rdist"]) <= thr)
    print(f"within {thr}bp of either end: alt {ar}/{len(alt)}  ref {rr}/{len(ref)}  ref_frac={rr/len(ref):.3f}")

# strand balance among ref reads
rf = sum(1 for r in ref if not r["rev"]); rr_ = len(ref) - rf
print("ref strand fwd/rev: %d/%d" % (rf, rr_))
# ref reads near ends: strand composition
for thr in (30,):
    nearf = sum(1 for r in ref if not r["rev"] and min(r["ldist"], r["rdist"]) <= thr)
    nearr = sum(1 for r in ref if r["rev"] and min(r["ldist"], r["rdist"]) <= thr)
    print(f"ref reads within {thr}bp of end: fwd {nearf}, rev {nearr}")

def fisher(a, b, c, d):
    # two-sided fisher for [[a,b],[c,d]]
    n1, n2, n = a + b, c + d, a + b + c + d
    best = None
    def comb(nn, kk):
        return math.exp(math.lgamma(nn + 1) - math.lgamma(kk + 1) - math.lgamma(nn - kk + 1))
    p_obs = comb(n1, a) * comb(n2, c) / comb(n, a + c)
    res = 0.0
    for x in range(0, min(n1, a + c) + 1):
        y = a + c - x
        if y < 0 or y > n2: continue
        p = comb(n1, x) * comb(n2, y) / comb(n, a + c)
        if p <= p_obs * (1 + 1e-9):
            res += p
    return res

pa = fisher(4, 0, rf, rr_)
print("alt 4 fwd / 0 rev vs ref %d/%d -> strand Fisher two-sided p = %.4f" % (rf, rr_, pa))
for thr in (30,):
    a_near = sum(1 for r in alt if min(r["ldist"], r["rdist"]) <= thr)
    a_far = len(alt) - a_near
    r_near = sum(1 for r in ref if min(r["ldist"], r["rdist"]) <= thr)
    r_far = len(ref) - r_near
    pe = fisher(a_near, a_far, r_near, r_far)
    print(f"end<= {thr}: alt {a_near}/{len(alt)} ref {r_near}/{len(ref)} -> Fisher two-sided p = {pe:.4f}")
# sequenced-read 5'/3' specific nearness of alt reads
print("alt seq-orientation dists: 5'=[%s] 3'=[%s]" % (
    ",".join(str(r["seq5dist"]) for r in alt), ",".join(str(r["seq3dist"]) for r in alt)))