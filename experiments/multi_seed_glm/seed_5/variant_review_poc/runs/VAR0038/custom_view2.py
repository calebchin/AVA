import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1

def walk(aln):
    """yield (ref_pos_abs, qpos) for aligned M/=/X positions."""
    rp = aln.reference_start
    qp = 0
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for _ in range(ln):
                yield rp, qp
                rp += 1; qp += 1
        elif op in (2, 3):  # D/N
            rp += ln
        elif op == 4:  # soft clip
            qp += ln
        elif op == 5:  # hard clip
            pass
        else:
            rp += ln  # conservative

def analyze(bam, label):
    alts, refs = [], []
    for r in bam.fetch(CHROM, POS0, POS1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        b = bq = nm = None
        for rp, qp in walk(r):
            if rp == POS0:
                b = r.query_sequence[qp]
                bq = r.query_qualities[qp]
                nm = r.get_tag("NM") if r.has_tag("NM") else None
                break
        if b is None:
            continue
        rec = (b, bq, nm, r.reference_start, r.is_reverse, aln_len := (r.reference_end - r.reference_start))
        (alts if b == "A" else refs).append(rec)
    out = {}
    out["label"] = label
    out["n_alt"] = len(alts); out["n_ref"] = len(refs)
    out["alt_nm_hist"] = dict(collections.Counter(x[2] for x in alts))
    out["ref_nm_hist"] = dict(sorted(collections.Counter(x[2] for x in refs).items()))
    out["alt_distinct_starts"] = len({x[3] for x in alts})
    out["alt_fwd_rev"] = (sum(1 for x in alts if not x[4]), sum(1 for x in alts if x[4]))
    print(out)
    return out

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
analyze(bt, "tumor")
analyze(bn, "normal")
