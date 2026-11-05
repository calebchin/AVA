import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 22253328 - 1
W = int(sys.argv[1]) if len(sys.argv) > 1 else 40
CAND = "A"

print("opening tumor...", flush=True)
fh = bam_access.open_tumor()
print("fetching window...", flush=True)
reads = list(fh.fetch("chr14", POS0 - W, POS0 + W + 1))
print("reads in window:", len(reads), flush=True)

pile = collections.defaultdict(collections.Counter)
for r in reads:
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
    if r.query_sequence is None or r.reference_start is None: continue
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None: continue
        b = r.query_sequence[qpos]
        if b != "N":
            pile[rpos][b] += 1

consensus = {rp: c.most_common(1)[0][0] for rp, c in pile.items()}

details = []
mism_by_pos = collections.defaultdict(collections.Counter)
for r in reads:
    if r.query_sequence is None or r.reference_start is None: continue
    if r.reference_end is not None and r.reference_end <= POS0: continue
    if r.reference_start > POS0: continue
    off = POS0 - r.reference_start
    seq = r.query_sequence
    if off >= len(seq): continue
    is_alt = seq[off] == CAND
    mm = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos == POS0: continue
        b = seq[qpos]
        cb = consensus.get(rpos)
        if cb is None or b == "N": continue
        if b != cb:
            mism_by_pos[rpos - POS0][ (b, cb) ] += 1
            mm.append((rpos - POS0, b))
    if is_alt:
        details.append({"strand": "-" if r.is_reverse else "+", "start": r.reference_start,
                        "len": len(seq), "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                        "extra_mism": mm})

print("non-consensus (vs majority) calls, any position, count:", flush=True)
for rp in sorted(mism_by_pos):
    tot = sum(mism_by_pos[rp].values())
    if tot >= 3:
        print(f"  pos {rp:+d}: {dict(mism_by_pos[rp])}", flush=True)
print("alt-read mismatch profiles (relative to position 0):", flush=True)
for d in details:
    print("  ", d, flush=True)
