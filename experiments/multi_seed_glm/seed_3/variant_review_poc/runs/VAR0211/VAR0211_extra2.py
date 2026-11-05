# Custom extra view v2 for VAR0211 (blind, read-level only).
# For each position in a window around the target, report consensus base and
# minority (non-consensus) counts, so neighboring misalignment/context is visible
# without knowing the reference genome.
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 131680246, "A", "T"
HALF = 60

def window(handle, halfwin=HALF, label=""):
    print(f"=== {label} window {POS - halfwin}-{POS + halfwin} ===")
    tgt = None
    for p in handle.pileup(CHROM, POS - 1 - halfwin, POS - 1 + halfwin):
        c = collections.Counter()
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                c["<del>"] += 1
                continue
            q = r.alignment.query_sequence
            bq = r.alignment.query_qualities
            qi = r.query_position
            base = q[qi] if qi is not None else None
            qual = bq[qi] if bq is not None and qi is not None else 0
            if base:
                c[base] += 1
                c[(base, "Q%d" % qual)] += 0  # keep keys unique; not needed
        total = sum(v for k, v in c.items() if isinstance(k, str))
        cons, cn = c.most_common(1)[0][:2] if c else (None, 0)
        minorities = {k: v for k, v in c.items() if isinstance(k, str) and k != cons and v > 0}
        if p.reference_pos == POS - 1:
            tgt = (total, cons, cn, c)
        if minorities or p.reference_pos == POS - 1:
            print(f"  pos={p.reference_pos + 1} total={total} cons={cons}:{cn} minorities={minorities}")
    if tgt:
        print(f"TARGET {POS}: total={tgt[0]} cons={tgt[1]}:{tgt[2]} full={ {k: v for k, v in tgt[3].items() if isinstance(k, str)} }")
    else:
        print(f"TARGET {POS}: NOT FOUND in pileup")

tf = open_tumor()
nf = open_normal()
window(tf, label="TUMOR")
print()
window(nf, label="NORMAL")
tf.close(); nf.close()