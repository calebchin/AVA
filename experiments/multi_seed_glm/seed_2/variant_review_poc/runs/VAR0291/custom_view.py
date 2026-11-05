import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 64138235
ZERO = POS - 1

def qpos_at(rec, target):
    seq = rec.query_sequence
    if seq is None or rec.cigartuples is None: return None
    rp = rec.reference_start; qp = 0; tq = None
    for op, ln in rec.cigartuples:
        if op in (0,7,8):
            if rp <= target < rp+ln:
                tq = qp + (target - rp); break
            rp += ln; qp += ln
        elif op in (1,4): qp += ln
        elif op in (2,3): rp += ln
    return tq

def load(name, fh):
    rows = []
    for rec in fh.fetch("chr6", ZERO-60, POS+60):
        if rec.is_secondary or rec.is_supplementary: continue
        tq = qpos_at(rec, ZERO)
        if tq is None: continue
        seq = rec.query_sequence; qual = rec.query_qualities
        first, last = rec.query_alignment_start, rec.query_alignment_end-1
        rows.append(dict(base=seq[tq], bq=int(qual[tq]),
            strand="-" if rec.is_reverse else "+", mapq=rec.mapping_quality,
            nm=rec.get_tag("NM") if rec.has_tag("NM") else -1,
            dl=tq-first, dr=last-tq, dup=rec.is_duplicate,
            start=rec.reference_start))
    return rows

def neighbor_scan(fh):
    nb = {}
    for rec in fh.fetch("chr6", ZERO-30, POS+30):
        if rec.is_secondary or rec.is_supplementary: continue
        seq = rec.query_sequence; qual = rec.query_qualities
        if seq is None or qual is None or rec.cigartuples is None: continue
        rp = rec.reference_start; qp = 0
        for op, ln in rec.cigartuples:
            if op in (0,7,8):
                for k in range(ln):
                    p = rp+k
                    if ZERO-25 <= p <= ZERO+25:
                        nb.setdefault(p, {}).setdefault(seq[qp+k], []).append(int(qual[qp+k]))
                rp += ln; qp += ln
            elif op in (1,4): qp += ln
            elif op in (2,3): rp += ln
    out = {}
    for p, d in sorted(nb.items()):
        tot = sum(len(v) for v in d.values())
        dom = max(d, key=lambda b: len(d[b]))
        out[p-ZERO] = dict(tot=tot, dom=dom, dom_n=len(d[dom]),
                           dom_bq_med=statistics.median(d[dom]), other=tot-len(d[dom]))
    return out

res = {}
det = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    det[name] = load(name, fh)
    res.setdefault("neighbor", {})[name] = neighbor_scan(fh)
    fh.close()

res["alt_reads_detail"] = [d for d in det["tumor"] if d["base"] in ("A","T")]
res["ref_bq_min"] = min(d["bq"] for d in det["tumor"] if d["base"] in ("G","C"))
res["neighbor"] = res.pop("neighbor")
json.dump({"detail": det, **res}, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/custom_view.json","w"), indent=1)

print("TUMOR alt-base reads at POS:")
for d in res["alt_reads_detail"]:
    print(d)
print("\nTUMOR ref reads with lowest BQ:")
refs = sorted([d for d in det["tumor"] if d["base"] in ("G","C")], key=lambda d: d["bq"])
for d in refs[:6]:
    print(d)
print("\nTUMOR neighbor pileup (offset -> dom, n, other_n, domBQmed):")
for k, v in res["neighbor"]["tumor"].items():
    print(k, v)
print("\nNORMAL neighbor pileup (offset -> dom, n, other_n):")
for k, v in res["neighbor"]["normal"].items():
    print(k, v)
