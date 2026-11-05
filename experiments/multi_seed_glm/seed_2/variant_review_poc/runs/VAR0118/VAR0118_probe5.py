"""Probe5: quantification for adjudication."""
import sys, collections
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 77064412
M7 = POS0 - 7

def md_mism_offsetset(aln):
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    if md is None:
        return None
    import re
    out = set()
    ref0 = aln.reference_start
    i = 0
    for m in re.finditer(r"(\d+)|([ACGTN])", md):
        if m.group(1):
            i += int(m.group(1)); continue
        out.add(ref0 + i)
        i += 1
    return out

def indel_count(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op in (1, 2))

def scan(bam, label):
    seen = {}
    for col in bam.pileup("chr7", POS0, POS0 + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, truncate=True):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            ci = pr.query_position
            if ci is None:
                continue
            r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
            q7 = r2q.get(M7)
            b7 = aln.query_sequence[q7].upper() if (q7 is not None and aln.query_sequence) else "."
            mm = md_mism_offsetset(aln)
            seen[id(aln)] = dict(center=aln.query_sequence[ci].upper(), b7=b7, rev=aln.is_reverse,
                                 mq=int(aln.mapping_quality), nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                 n_mm=(len(mm) if mm is not None else None),
                                 mm_has_center=bool(mm and POS0 in mm),
                                 n_indels=indel_count(aln))
    # dedupe by read name+start (pair overlaps possible)
    return list(seen.values())

bt = bam_access.open_tumor(); T = scan(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); N = scan(bn, "normal"); bn.close()

for lab, R in (("TUMOR", T), ("NORMAL", N)):
    print(f"\n===== {lab} ===== reads: {len(R)}")
    for center in ("G", "A"):
        grp = [e for e in R if e["center"] == center]
        nms = sorted(e["nm"] for e in grp if e["nm"] is not None)
        n_mm = sorted(e["n_mm"] for e in grp if e["n_mm"] is not None)
        clean = sum(1 for e in grp if e["n_mm"] == 0)
        mq = sorted(e["mq"] for e in grp)
        ind = sum(e["n_indels"] for e in grp)
        b7c = sum(1 for e in grp if e["b7"] == "C")
        inf = sum(1 for e in grp if e["b7"] != ".")
        print(f" center={center} n={len(grp)} clean_reads={clean} NM(min..max)={nms[:1]}..{nms[-1:]} "
              f"NM_list={nms} nMM_list={n_mm} indel_ops_total={ind} MQ_list={mq} "
              f"C@(-7)={b7c}/{inf}")
        rev = sum(1 for e in grp if e["rev"])
        print(f"   strand fwd={len(grp)-rev} rev={rev}")
# co-occurrence fisher: alt reads with -7C vs all informative reads with -7C
for lab, R in (("tumor", T), ("normal", N)):
    inf = [e for e in R if e["b7"] != "."]
    alt = [e for e in inf if e["center"] == "A"]
    ref = [e for e in inf if e["center"] == "G"]
    tt = fisher_exact([[sum(1 for e in alt if e["b7"]=="C"), sum(1 for e in alt if e["b7"]=="T")],
                       [sum(1 for e in ref if e["b7"]=="C"), sum(1 for e in ref if e["b7"]=="T")]])
    print(f"{lab}: fisher co-occurrence (C@-7 vs center-A): p={tt[1]:.3g}; "
          f"alt C@-7 {sum(1 for e in alt if e['b7']=='C')}/{len(alt)}, "
          f"ref C@-7 {sum(1 for e in ref if e['b7']=='C')}/{len(ref)}")
# tumor vs normal alt counts
p_tn = fisher_exact([[7, 98], [1, 69]])
print(f"tumor-vs-normal alt counts fisher p={p_tn[1]:.3g}")
print("DONE probe5")