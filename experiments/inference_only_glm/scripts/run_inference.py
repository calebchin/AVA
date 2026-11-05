"""Stage 2: single-pass LLM inference per variant via Ollama (no tools, no code execution).

usage: run_inference.py --seed N [--model glm-5.3-flash:cloud] [--workers 4] [--limit K] [--out-root DIR]
Reads features/<id>.txt (compact evidence) + prompt_template.txt; writes
<out-root>/seed_N/runs/<id>/{adjudication.json,raw_response.json,prompt.txt}.
Only the unlabeled variant list is used. Resumable (valid adjudication.json is skipped).
Invalid/unparseable output is retried with the SAME seed (up to --attempts).
"""
import argparse, csv, json, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--model", default="glm-5.3-flash:cloud")
ap.add_argument("--workers", type=int, default=4)
ap.add_argument("--attempts", type=int, default=4)
ap.add_argument("--limit", type=int, default=None)
ap.add_argument("--ids", default=None, help="comma-separated variant_ids (testing)")
ap.add_argument("--ids-file", default=None, help="file with one variant_id per line")
ap.add_argument("--template", default=os.path.join(ROOT, "prompt_template.txt"))
ap.add_argument("--out-root", default=ROOT)
ap.add_argument("--host", default="http://localhost:11434")
a = ap.parse_args()

SCHEMA = {
    "type": "object",
    "properties": {
        "reasoning_trace": {"type": "string"},
        "verdict_object": {
            "type": "object",
            "properties": {
                "variant_id": {"type": "string"},
                "verdict": {"type": "string", "enum": ["real", "artifact"]},
                "p_real": {"type": "number"},
                "confidence": {"type": "string", "enum": ["low", "medium", "high"]},
                "decisive_features": {"type": "array", "items": {"type": "string"}},
                "justification": {"type": "string"},
                "key_features": {"type": "object"},
            },
            "required": ["variant_id", "verdict", "p_real", "confidence", "decisive_features",
                         "justification", "key_features"],
        },
    },
    "required": ["reasoning_trace", "verdict_object"],
}
TEMPLATE = open(a.template).read()
SEED_DIR = os.path.join(a.out_root, f"seed_{a.seed}")
RUNS = os.path.join(SEED_DIR, "runs")
rows = list(csv.DictReader(open(os.path.join(ROOT, "variants_unlabeled.csv"))))
if a.ids: rows = [r for r in rows if r["variant_id"] in set(a.ids.split(","))]
if a.ids_file: keep = set(open(a.ids_file).read().split()); rows = [r for r in rows if r["variant_id"] in keep]
if a.limit: rows = rows[:a.limit]


def build_prompt(r):
    ev = open(os.path.join(ROOT, "features", r["variant_id"] + ".txt")).read()
    p = TEMPLATE
    for k in ("variant_id", "chrom", "pos", "ref", "alt"):
        p = p.replace("{" + k + "}", r[k])
    return p.replace("{evidence}", ev.rstrip("\n"))   # evidence last: its text can't be re-substituted


def parse_json(s):
    """Parse the model's reply; tolerate ```json fences / surrounding prose (harness-side only)."""
    s = s.strip()
    try:
        return json.loads(s)
    except Exception:
        i, j = s.find("{"), s.rfind("}")
        if i < 0 or j <= i: raise
        return json.loads(s[i:j + 1])


def valid(d, vid):
    try:
        vo = d["verdict_object"]
        return (isinstance(d["reasoning_trace"], str) and d["reasoning_trace"].strip() != ""
                and vo["verdict"] in ("real", "artifact") and vo["confidence"] in ("low", "medium", "high")
                and isinstance(vo["p_real"], (int, float)) and 0 <= vo["p_real"] <= 1)
    except Exception:
        return False


def chat(prompt):
    body = json.dumps({"model": a.model, "stream": False, "format": SCHEMA,
                       "messages": [{"role": "user", "content": prompt}],
                       "options": {"seed": a.seed}}).encode()
    req = urllib.request.Request(a.host + "/api/chat", body, {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=1800) as resp:
        return json.load(resp)


def run(r):
    vid = r["variant_id"]; d = os.path.join(RUNS, vid); adj = os.path.join(d, "adjudication.json")
    if os.path.exists(adj):
        try:
            if valid(json.load(open(adj)), vid): return vid, "skip", 0
        except Exception: pass
    os.makedirs(d, exist_ok=True)
    prompt = build_prompt(r); open(os.path.join(d, "prompt.txt"), "w").write(prompt)
    err, errors = "?", []
    for attempt in range(1, a.attempts + 1):
        try:
            t0 = time.time(); resp = chat(prompt)
            content = resp.get("message", {}).get("content", "")
            raw = dict(attempt=attempt, prior_errors=errors, seconds=round(time.time() - t0, 1), response=resp)
            open(os.path.join(d, "raw_response.json"), "w").write(json.dumps(raw, indent=1))
            parsed = parse_json(content)
            parsed["verdict_object"].setdefault("variant_id", vid)
            if valid(parsed, vid):
                open(adj, "w").write(json.dumps(parsed, indent=1))
                return vid, "ok", attempt
            err = "schema-invalid output"
        except Exception as e:
            err = f"{type(e).__name__}: {str(e)[:150]}"
        errors.append(err); time.sleep(5 * attempt)
    return vid, "FAILED " + err, a.attempts


os.makedirs(RUNS, exist_ok=True)
json.dump(dict(model=a.model, seed=a.seed, options={"seed": a.seed}, note="temperature/thinking at model defaults",
               prompt_template=os.path.abspath(a.template)), open(os.path.join(SEED_DIR, "config.json"), "w"), indent=1)
fails = 0
with ThreadPoolExecutor(a.workers) as ex:
    for i, (vid, st, n) in enumerate(ex.map(run, rows), 1):
        if st.startswith("FAILED"): fails += 1; print(vid, st, flush=True)
        if i % 10 == 0 or i == len(rows): print(f"seed {a.seed}: {i}/{len(rows)} done, {fails} failed", flush=True)
print(f"finished seed {a.seed}: {len(rows)} variants, {fails} failed")
