"""usage: make_manifest.py SEED_DIR  -> SEED_DIR/manifest.csv + short summary (no labels, no scoring)."""
import csv, json, os, sys, collections
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); S = sys.argv[1]
ids = [r["variant_id"] for r in csv.DictReader(open(os.path.join(ROOT, "variants_unlabeled.csv")))]
rows, errs = [], []
for v in ids:
    feat = os.path.exists(os.path.join(ROOT, "features", v + ".txt"))
    try:
        d = json.load(open(os.path.join(S, "runs", v, "adjudication.json"))); vo = d["verdict_object"]
        ok = vo["verdict"] in ("real", "artifact") and isinstance(vo["p_real"], (int, float)) and bool(d["reasoning_trace"])
    except Exception as e:
        vo, ok = {}, False
    if not ok: errs.append(v)
    rows.append(dict(variant_id=v, verdict=vo.get("verdict", ""), p_real=vo.get("p_real", ""),
                     confidence=vo.get("confidence", ""), evidence_ok=feat, adjudication_ok=ok))
with open(os.path.join(S, "manifest.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
g = [r for r in rows if r["adjudication_ok"]]
print(f"expected={len(ids)} ok={len(g)} failed/missing={len(errs)}", dict(collections.Counter(r["verdict"] for r in g)))
if errs: print("missing/invalid:", errs[:30])
