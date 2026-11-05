"""Stage 1: run the (unmodified) extractor once per variant; save raw JSON + compact text.

Output: features/<variant_id>.json (raw) and features/<variant_id>.txt (compact, LLM input).
Resumable: variants with both files already present are skipped. Uses only the unlabeled list.
"""
import csv, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from format_features import format_compact

PY = os.path.join(ROOT, "venv", "bin", "python")
EXTRACT = os.path.join(HERE, "extract_pileup_features.py")
FEAT = os.path.join(ROOT, "features")
workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
rows = list(csv.DictReader(open(os.path.join(ROOT, "variants_unlabeled.csv"))))


def run(r):
    vid = r["variant_id"]; js = os.path.join(FEAT, vid + ".json"); tx = os.path.join(FEAT, vid + ".txt")
    if os.path.exists(js) and os.path.exists(tx):
        return vid, "skip"
    for attempt in range(5):
        if attempt: time.sleep(5 * attempt)
        p = subprocess.run([PY, EXTRACT, "--variant_id", vid, "--chrom", r["chrom"], "--pos", r["pos"],
                            "--ref", r["ref"], "--alt", r["alt"], "--out", js], capture_output=True, text=True)
        if p.returncode == 0:
            open(tx, "w").write(format_compact(json.load(open(js))))
            return vid, "ok"
    return vid, "FAILED: " + p.stderr.strip().splitlines()[-1][:200]


os.makedirs(FEAT, exist_ok=True)
fails = 0
with ThreadPoolExecutor(workers) as ex:
    for i, (vid, st) in enumerate(ex.map(run, rows), 1):
        if st.startswith("FAILED"):
            fails += 1; print(vid, st, flush=True)
        if i % 20 == 0: print(f"{i}/{len(rows)} done, {fails} failed", flush=True)
print(f"finished: {len(rows)} variants, {fails} failed")
