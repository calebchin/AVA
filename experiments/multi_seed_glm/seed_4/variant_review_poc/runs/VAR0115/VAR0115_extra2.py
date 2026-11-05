import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

VPOS0 = 55767454  # 0-based

def mismatches(aln):
    ref = aln.get_reference_sequence().upper()
    q = aln.query_sequence.upper()
    qal = aln.get_aligned_pairs(matches_only=True)
    out = []
    for rpos, qpos in qal:
        if rpos == VPOS0:
            continue
        try:
            if q[qpos] != ref[rpos - aln.reference_start]:
                pass
        except Exception:
            pass
    # more robust: use comparison of query against reference at aligned pairs
    for rpos, qpos in qal:
        if rpos is None or qpos is None:
            continue
        try:
            rb = aln.get_reference_sequence()[rpos - aln.reference_start].upper()
        except Exception:
            continue
        if qpos >= len(q):
            continue
        if q[qpos] != rb:
            out.append((rpos + 1, q[qpos], rb))
    return out

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"===== {tag} =====")
    classes = {}
    for col in bam.pileup("chr19", VPOS0, VPOS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != VPOS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            mq = aln.mapping_quality
            key = (base, mq)
            classes.setdefault(key, []).append(aln)
    for key in sorted(classes):
        alns = classes[key]
        mm = Counter()
        nmm = 0
        for aln in alns:
            m = mismatches(aln)
            nmm += len(m)
            for r, qb, rb in m:
                mm[r] += 1
        print(key, "n=%d" % len(alns), "reads_with_mm=%d" % sum(1 for aln in alns if mismatches(aln)), "mean_mm=%.2f" % (nmm/len(alns)))
        print("   top mismatch positions:", mm.most_common(8))
