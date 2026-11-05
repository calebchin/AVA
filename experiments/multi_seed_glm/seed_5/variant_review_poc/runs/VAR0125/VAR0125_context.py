#!/usr/bin/env python
"""Context scan v2 for VAR0125: use NORMAL pileup as reference proxy per position.

For each position in chr6:155025024-155025204 (90bp window) compare tumor vs
normal base counts. Flag positions where the TUMOR has >=2 supporting reads of a
minor base that is absent or rare in the NORMAL (candidate additional somatic
variants / local corruption), plus any position where reads that carry the
candidate ALT are concordant or discordant with nearby tumor-specific changes.
"""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 155025114 - 1
WIN = 90
LO, HI = POS0 - 90, POS0 + 90

def counts(bam, lo, hi):
    out = {}
    import time
    CH = 20
    for clo in range(lo, hi, CH):
        chi = min(clo + CH, hi)
        for attempt in range(4):
            try:
                for col in bam.pileup("chr6", clo, chi, truncate=False, stepper="nofilter",
                                      max_depth=1_000_000, min_base_quality=0):
                    p = col.reference_pos
                    c = {}
                    for pr in col.pileups:
                        a = pr.alignment
                        qpos = pr.query_position
                        if qpos is None or a.query_sequence is None or a.is_duplicate or a.is_secondary or a.is_supplementary:
                            continue
                        b = a.query_sequence[qpos].upper()
                        if b in "ACGT":
                            c[b] = c.get(b, 0) + 1
                    out[p] = c
                break
            except (ValueError, OSError) as e:
                if attempt == 3:
                    print(f"WARN: chunk {clo+1}-{chi} failed: {e}", file=sys.stderr)
                time.sleep(2)
    return out

tn = bam_access.open_tumor(); nn = bam_access.open_normal()
tc = counts(tn, LO, HI); nc = counts(nn, LO, HI); tn.close(); nn.close()

rows = []
for p in range(LO, HI):
    t, n = tc.get(p, {}), nc.get(p, {})
    if not t:
        continue
    tmaj = max(t, key=lambda b: t[b])
    # reference proxy: normal majority if normal has data, else tumor majority
    nmaj = max(n, key=lambda b: n[b]) if n else tmaj
    ref = nmaj if nmaj != tmaj else tmaj
    minor_t = {b: c for b, c in t.items() if b != ref}
    minor_n = {b: c for b, c in n.items() if b != ref}
    flag = sum(minor_t.values()) >= 2 and sum(minor_t.values()) >= 3 * max(1, sum(minor_n.values()))
    rows.append(dict(pos=p + 1, ref_proxy=ref, t=sorted(t.items()), n=sorted(n.items()),
                     tumor_minor=minor_t, normal_minor=minor_n,
                     somatic_like=sorted(minor_t.items())))

hot = [r for r in rows if r["tumor_minor"]]
# tumor-specific minor alleles (present in tumor, <=1 in normal)
cands = []
for r in hot:
    for b, c in r["tumor_minor"].items():
        cn = r["normal_minor"].get(b, 0)
        if c >= 2 and c >= 3 * (cn + 1):
            cands.append(dict(pos=r["pos"], base=b, tumor=c, normal=cn))
print(json.dumps(dict(window=dict(start=LO + 1, end=HI), tumor_specific_minor=cands), indent=1))