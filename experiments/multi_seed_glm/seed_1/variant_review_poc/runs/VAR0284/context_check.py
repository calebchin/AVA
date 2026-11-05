"""Context check for VAR0284: local consensus sequence around the locus from
tumor ref reads, plus lane/tile spread of alt reads (artifact clustering check)."""
import sys, os, json, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor

CHROM, POS = "chr2", 42934941
POS0 = POS - 1
W = 12

sam = open_tumor()
reads = [r for r in sam.fetch(CHROM, POS0 - W, POS0 + W)
         if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]

print("readname | locus_flanking_consensus (locus-12..locus+12), from each read")
seqs = []
for r in reads:
    base = None
    sub = ""
    for pair in r.get_aligned_pairs():
        rp, qpos = pair[1], pair[0]
        if rp is not None and POS0 - W <= rp <= POS0 + W and qpos is not None:
            sub += r.query_sequence[qpos]
    if base is not None or sub:
        seqs.append((r.query_name, r.is_reverse, sub))

print(f"n reads with flank span: {len(seqs)}")
# build consensus per offset
cons = {}
for off in range(-W, W + 1):
    votes = collections.Counter()
    for qn, rev, sub in seqs:
        idx = off + W
        if 0 <= idx < len(sub):
            votes[sub[idx]] += 1
    cons[off] = votes.most_common(1)[0] if votes else None
ctx = "".join(cons[o][0] if cons[o] else "?" for o in range(-W, W + 1))
print("consensus (locus at col 13, should be C):", ctx)
print("marker positions votes at locus:", cons[0])
print("votes at -1..+2 offsets:", [(o, cons[o]) for o in (-2, -1, 1, 2)])
sam.close()

# alt-read flowcell coordinates from custom_detail.json
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_detail.json")))
print("\nalt qnames parse (lane:tile:x:y):")
for a in d["tumor"]["alt_detail"]:
    q = a["qname"]
    parts = q.split(":")
    print(q, "-> lane", parts[2], "tile", parts[3], "x", parts[4], "y", parts[5])