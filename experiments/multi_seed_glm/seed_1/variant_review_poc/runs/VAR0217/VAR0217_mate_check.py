# VAR0217 mate / fragment-level check: for every read overlapping the locus,
# group primary reads by fragment (qname) and report all bases seen at the
# target by any read of the fragment (including overlapping mates).
# NOTE: handle is stream-once, so a single fetch pass is used.
import sys
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr13"
POS0 = 42710566
LO, HI = POS0 - 1, POS0 + 2   # small window; only POS0 matters

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    frag_bases = defaultdict(list)   # qname -> [(base,bq,strand,read_start,qp,dup)]
    bam = opener()
    try:
        for r in bam.fetch(CHROM, LO, HI):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            # find query index at POS0 via aligned pairs
            qp = None
            for ap in r.get_aligned_pairs():
                if ap[1] == POS0 and ap[0] is not None:
                    qp = ap[0]
                    break
            if qp is None:
                continue
            if r.is_duplicate:
                base = "(dupflag)"
            try:
                base = r.query_sequence[qp].upper()
                bq = r.query_qualities[qp]
            except Exception:
                base, bq = None, None
            frag_bases[r.query_name].append(dict(base=base, bq=bq,
                                                 strand="-" if r.is_reverse else "+",
                                                 start=r.reference_start, qp=qp,
                                                 dup=bool(r.is_duplicate)))
    finally:
        try:
            bam.close()
        except Exception:
            pass

    multi = {q: v for q, v in frag_bases.items() if len(v) > 1}
    print(f"== {name}: fragments overlapping locus = {len(frag_bases)}")
    for q, v in sorted(multi.items()):
        print(f"   OVERLAP-PAIR {q}: {v}")
    # fragments whose reads at the locus disagree with each other
    for q, v in multi.items():
        bases = set(x["base"] for x in v)
        if len(bases) > 1:
            print(f"   MISMATCHED-PAIR {q}: {v}")