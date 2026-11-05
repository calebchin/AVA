"""Custom derived features for VAR0135 chr20:47367694 A>C (fetch-based, unfiltered).

Adds: +/-12bp window base composition (read-level, all base qualities counted),
per-alt-read detail (query position of variant base within read, base quality,
MAPQ, NM, fragment start), and neighboring-position non-consensus counts.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from collections import Counter
from bam_access import open_tumor, open_normal

P = 47367694
p0 = P - 1
out = {"tumor": {}, "normal": {}}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    win = {}
    for R in range(P - 12, P + 12):
        c = Counter()
        for a in bam.fetch("chr20", R - 1, R):
            pairs = a.get_aligned_pairs()
            for qs, rp in pairs:
                if rp == R - 1 and qs is not None:
                    seq = a.query_sequence
                    c[seq[qs]] += 1
                    break
        win[str(R)] = dict(c)
    details = []
    for a in bam.fetch("chr20", p0, p0 + 1):
        pairs = a.get_aligned_pairs()
        qp = None
        for qs, rp in pairs:
            if rp == p0:
                qp = qs
                break
        if qp is None:
            continue
        seq, quals = a.query_sequence, a.query_qualities
        if seq[qp] != "C":
            continue
        details.append({
            "qname": a.query_name, "flag": a.flag, "mapq": int(a.mapping_quality),
            "bq": int(quals[qp]), "qpos": qp, "read_len": len(seq),
            "qpos_rel": round(qp / len(seq), 3), "nm": a.get_tag("NM") if a.has_tag("NM") else None,
            "start": int(a.reference_start),
        })
    out[name] = {"window_bases": win, "alt_reads": details}
    bam.close()

print(json.dumps(out, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0135/evidence.json") as f:
    ev = json.load(f)
ev["derived_VAR0135"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0135/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)