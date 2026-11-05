import sys, re
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

VPOS0 = 55767454

def md_mismatch_positions(aln):
    if not aln.has_tag("MD"):
        return None
    md = aln.get_tag("MD")
    refpos = aln.reference_start
    out = []
    for tok in re.findall(r"(\d+)([ACGTNacgtn]|\^[ACGTNacgtn]+)?", md):
        num, op = tok[0], tok[1] if len(tok) > 1 else None
        refpos += int(num)
        if op and not op.startswith("^"):
            out.append(refpos + 1)  # 1-based ref pos of substitution
    return out

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"===== {tag} =====")
    groups = {}
    for col in bam.pileup("chr19", VPOS0, VPOS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != VPOS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            mq = aln.mapping_quality
            cls = (base, "lowMQ<=27" if mq <= 27 else "highMQ>27")
            md = md_mismatch_positions(aln)
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            groups.setdefault(cls, []).append((aln.query_name, md, nm, aln.reference_end - aln.reference_start))
    for cls in sorted(groups):
        rows = groups[cls]
        pos_counter = Counter()
        n_md_missing = 0
        nm_dist = Counter()
        for _, md, nm, span in rows:
            if md is None:
                n_md_missing += 1
                continue
            nm_dist[nm] += 1
            for p in md:
                pos_counter[p] += 1
        print(cls, "n=%d" % len(rows), "MD_missing=%d" % n_md_missing, "NM dist:", dict(nm_dist))
        print("   shared mismatch pos (pos:count):", sorted(pos_counter.most_common(10)))
        # show example alt read md
        for r in rows[:12]:
            print("     ", r[0], "NM=", r[2], "span=", r[3], "mm_pos=", r[1])
