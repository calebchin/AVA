import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 31468784
win = 40

def scan(handle, label):
    counts = {}
    for r in handle.fetch("chr5", POS-1-win, POS-1+win):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos is None or qpos is None:
                continue
            off = refpos + 1 - POS
            if -win <= off <= win:
                counts.setdefault(off, collections.Counter())[seq[qpos]] += 1
    lines = []
    for off in sorted(counts):
        c = counts[off]
        tot = sum(c.values())
        maj, malt = c.most_common(1)[0]
        nonmaj = sum(n for b, n in c.items() if b != maj)
        flag = "  <-- NON-REF" if off == 0 or nonmaj > 3 else ""
        lines.append(f"off={off:+4d} depth={tot:3d} " + " ".join(f"{b}:{n}" for b, n in sorted(c.items(), key=lambda kv: -kv[1])) + flag)
    print(f"--- {label} local pileup chr5:{POS-win}..{POS+win} (dups excluded) ---")
    print("\n".join(lines))
    return {str(o): dict(c) for o, c in counts.items()}

out = {
    "variant_id": "VAR0270",
    "derived": {
        "method": "custom local pileup scan +-40bp, duplicates/secondary/supplementary excluded; pairs are (qpos,refpos)",
        "tumor_local_pileup": scan(open_tumor(), "TUMOR"),
        "normal_local_pileup": scan(open_normal(), "NORMAL"),
    },
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0270/evidence.json") as f:
    base = json.load(f)
base["derived"] = out["derived"]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0270/evidence.json", "w") as f:
    json.dump(base, f, indent=2)
print("\nmerged derived features into evidence.json")
