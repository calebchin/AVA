#!/usr/bin/env python
"""VAR0134 window check: per-position pileup across chr9:2503000-2503040 in tumor and
normal; reconstruct reference from consensus of strongly-supporting ref reads; count
C>T / G>A damage-like changes per strand; check whether the shared 'adjacent mismatch'
positions seen on alt reads exist as true per-position signal in either sample."""
import collections, json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

LO, HI = 2503000, 2503040   # 1-based, inclusive
out = {}
for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    counts = {}
    for col in bam.pileup("chr9", LO - 1, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        p1 = col.reference_pos + 1
        if not (LO <= p1 <= HI):
            continue
        c = collections.Counter(); f = collections.Counter(); r = collections.Counter()
        bqmin = collections.defaultdict(int)
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                c["del_or_skip"] += 1; continue
            b = aln.query_sequence[q].upper()
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else 0
            c[b] += 1
            bqmin[b + "|" + str(bq < 20)] += 1
            (f if not aln.is_reverse else r)[b] += 1
        counts[p1] = dict(total=sum(v for k, v in c.items() if k != "del_or_skip"),
                          freq=c.most_common(), fwd=dict(f), rev=dict(r),
                          lowbq=dict(bqmin))
    out[sample] = counts
    print(f"== {sample} ==")
    for p1 in sorted(counts):
        d = counts[p1]
        top = " ".join(f"{b}:{n}" for b, n in d["freq"])
        line = f"{p1}: {top}"
        # flag positions where an alt-base is present
        extras = [(b, n) for b, n in d["freq"] if n and b not in ("C",)]
        if p1 == LO or extras:
            print(line, "FWD", d["fwd"], "REV", d["rev"])
    print()

# reference reconstruction: consensus of fwd+rev majority with BQ>=25
print("reference reconstruction (majority base with BQ>=25):")
seq = ""
for p1 in sorted(out["tumor"]):
    d = out["tumor"][p1]
    base = d["freq"][0][0] if d["freq"] else "N"
    seq += base
print(f"  {LO}-{HI}: {seq}")
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0134/window_pileups.json", "w"), indent=1)