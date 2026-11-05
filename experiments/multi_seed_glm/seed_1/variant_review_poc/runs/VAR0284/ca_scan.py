"""Per-site census of the C>A forward-strand calls in the window and the local
context motifs, to see whether the locus C>A is a singleton error class or a
multi-read cluster like the candidate site."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bam_access import open_tumor

CHROM, POS = "chr2", 42934941
POS0 = POS - 1
WIN = 120

for _try in range(8):
    try:
        sam = open_tumor(); break
    except Exception:
        pass
reads = [r for r in sam.fetch(CHROM, POS0 - WIN, POS0 + WIN)
         if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
print("n reads:", len(reads))

# per-offset: observed bases with BQ
votes = collections.defaultdict(lambda: collections.defaultdict(list))
for i, r in enumerate(reads):
    quals = r.query_qualities
    for pair in r.get_aligned_pairs(with_seq=False):
        qpos, rp = pair[0], pair[1]
        if qpos is None or rp is None or not (POS0 - WIN <= rp <= POS0 + WIN):
            continue
        votes[rp][r.query_sequence[qpos]].append((r.query_name, quals[qpos], "-" if r.is_reverse else "+"))

# consensus
cons = {rp: Counter(max(c.items(), key=lambda kv: sum(1 for _ in kv[1])) if False else None) for rp, c in []}
cons = {}
for rp, c in votes.items():
    counts = {b: len(v) for b, v in c.items()}
    tot = sum(counts.values())
    if tot >= 3:
        best, n = max(counts.items(), key=lambda kv: kv[1])
        if n / tot >= 0.7:
            cons[rp] = best

sites = []
for rp, c in votes.items():
    if rp not in cons:
        continue
    alt = "A" if cons[rp] == "C" else None
    if alt and len(c.get(alt, [])):
        sites.append((rp, len(c["A"]), cons[rp], sorted(c["A"], key=lambda x: -x[1])))

print(f"\nC consensus sites with A observations within +/-{WIN} bp: {len(sites)}")
for rp, na, ref, det in sorted(sites):
    fwd = sum(1 for _, _, s in det if s == "+")
    ctx = "".join(cons.get(o, "?") for o in range(rp - 2, rp + 3))
    print(f"  pos {rp} (dist {rp-POS0:+d}) ref={ref} altA_n={na} fwd={fwd} ctx={ctx} detail={det}")

sam.close()