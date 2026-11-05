import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 88422638, "C", "A"
pos0 = POS1 - 1
R = 30

def scan(bam, tag):
    from collections import defaultdict
    per_pos = defaultdict(lambda: defaultdict(int))
    depth = defaultdict(int)
    for col in bam.pileup(CHROM, pos0 - R, pos0 + R, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            depth[p] += 1
            if b != "C" and p in range(pos0 - R, pos0 + R):
                # record non-ref bases (ref assumed C at site; neighbors unknown,
                # so record all counts to derive ref by plurality)
                pass
            per_pos[p][b] += 1
    res = {}
    for p in sorted(range(pos0 - R, pos0 + R)):
        counts = per_pos.get(p, {})
        tot = sum(counts.values())
        plurality, n = max(counts.items(), key=lambda kv: kv[1]) if counts else (None, 0)
        # A counts relative to non-caller-ref: just report A-fraction and plurality base
        a_count = counts.get(ALT, 0)
        res[p + 1] = dict(n=tot, plurality=plurality, a_count=a_count,
                          a_frac=round(a_count / tot, 4) if tot else None)
    return res

bt = bam_access.open_tumor()
t = scan(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
n = scan(bn, "normal")
bn.close()

out = dict(tumor=t, normal=n)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0035/window_scan.json", "w") as fh:
    json.dump(out, fh, indent=2)

# print positions with elevated A counts or plurality != C
for p, d in sorted(t.items(), key=lambda kv: -kv[1]["a_frac"] if kv[1]["a_frac"] is not None else 0):
    if d["plurality"] != "C" or (d["a_frac"] or 0) > 0.02:
        print("TUMOR", p, d)
print("---")
for p, d in sorted(n.items(), key=lambda kv: -kv[1]["a_frac"] if kv[1]["a_frac"] is not None else 0):
    if d["plurality"] != "C" or (d["a_frac"] or 0) > 0.02:
        print("NORMAL", p, d)
print("site ref plurality tumor:", t[pos0 + 1]["plurality"], "normal:", n[pos0 + 1]["plurality"])