#!/usr/bin/env python
"""Build run340_manifest.csv for ONE seed straight from disk (no labels, no scoring).

Reads <seed>/variant_review_poc/runs/<variant_id>/{adjudication,evidence}.json for every
variant in <seed>/review_run/sample340_blinded.csv, writes
<seed>/review_run/run340_manifest.csv, and prints a SHORT summary (counts, p_real
distribution, failures) so the orchestrator never has to read the JSON files itself.
"""
import csv, json, os, collections

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "variant_review_poc", "runs")
LOCI = os.path.join(HERE, "review_run", "sample340_blinded.csv")
OUT = os.path.join(HERE, "review_run", "run340_manifest.csv")


def load(path):
    try:
        with open(path) as fh:
            return json.load(fh), None
    except FileNotFoundError:
        return None, "missing"
    except Exception as e:
        return None, f"unparseable: {e}"


ids = [r["variant_id"] for r in csv.DictReader(open(LOCI))]
rows, errors = [], []
for vid in ids:
    ev, ev_err = load(os.path.join(RUNS, vid, "evidence.json"))
    adj, adj_err = load(os.path.join(RUNS, vid, "adjudication.json"))
    v = (adj or {}).get("verdict_object", adj) or {}   # accept flat or nested schema
    verdict, p, conf = v.get("verdict"), v.get("p_real"), v.get("confidence")
    adj_ok = adj_err is None and verdict in ("real", "artifact") and isinstance(p, (int, float))
    if ev_err: errors.append((vid, f"evidence {ev_err}"))
    if adj_err: errors.append((vid, f"adjudication {adj_err}"))
    elif not adj_ok: errors.append((vid, "adjudication missing/invalid verdict or p_real"))
    rows.append(dict(variant_id=vid, verdict=verdict or "", p_real=p if p is not None else "",
                     confidence=conf or "", evidence_ok=ev_err is None, adjudication_ok=adj_ok))

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["variant_id", "verdict", "p_real", "confidence",
                                       "evidence_ok", "adjudication_ok"])
    w.writeheader(); w.writerows(rows)

good = [r for r in rows if r["adjudication_ok"]]
print(f"manifest: {OUT}")
print(f"variants expected={len(ids)} adjudication_ok={len(good)} "
      f"evidence_ok={sum(r['evidence_ok'] for r in rows)}")
print("verdicts:", dict(collections.Counter(r["verdict"] for r in good)))
bins = collections.Counter(min(int(float(r["p_real"]) * 5), 4) for r in good)
print("p_real histogram (0-.2,.2-.4,.4-.6,.6-.8,.8-1):", [bins.get(i, 0) for i in range(5)])
print("confidence:", dict(collections.Counter(r["confidence"] for r in good)))
print(f"failures: {len(errors)}")
for vid, e in errors[:50]:
    print(f"  {vid}: {e}")
if len(errors) > 50: print(f"  ... and {len(errors) - 50} more")
