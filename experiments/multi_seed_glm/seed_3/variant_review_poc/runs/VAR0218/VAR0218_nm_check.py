import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
import statistics

POS = 17845756; CHROM = "chr1"
nms = {"ref": [], "alt": []}
for r in open_tumor().fetch(CHROM, POS-1, POS):
    if r.is_secondary or r.is_supplementary or r.mapq == 0: continue
    base = None
    rp = r.reference_start; qi = 0
    for ctype, clen in r.cigartuples:
        if ctype in (0, 7, 8):
            if rp <= POS-1 < rp+clen:
                base = r.query_sequence[qi + (POS-1-rp)]; break
            rp += clen; qi += clen
        elif ctype == 1: qi += clen
        elif ctype == 2: rp += clen
        elif ctype in (4, 5, 6): qi += clen
    if base is None: continue
    k = "alt" if base == "G" else "ref"
    nm = r.get_tag("NM") if r.has_tag("NM") else -1
    nms[k].append(nm)
    print(f"{k} {'rev' if r.is_reverse else 'fwd'} dup={r.is_duplicate} cig={r.cigarstring} nm={nm} mapq={r.mapq}")
print()
for k in ("ref", "alt"):
    v = nms[k]
    print(k, "n=", len(v), "meannm=%.2f" % statistics.mean(v), "median", statistics.median(v), "max", max(v))