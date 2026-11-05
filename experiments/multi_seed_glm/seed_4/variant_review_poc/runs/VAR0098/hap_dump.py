import re, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS = 127619598
MARKERS = [127619568, 127619572, 127619573, 127619620, 127619638, 127619657, 127619673]

def md_mis(md):
    out = []; pos = 0
    for m in re.finditer(r"(\d+)|(\^([ACGTN]+))|([ACGTN])", md):
        if m.group(1): pos += int(m.group(1))
        elif m.group(2): pos += len(m.group(3))
        else: out.append((pos + 1, m.group(4))); pos += 1  # 1-based offset within alignment, ref base
    return out

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("##### %s" % tag)
    for col in bam.pileup("chr3", POS - 1, POS, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS - 1:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qp].upper()
            r2q = {rpos: qpos for qpos, rpos in a.get_aligned_pairs() if qpos is not None and rpos is not None}
            hap = {p: a.query_sequence[r2q[p]].upper() for p in MARKERS if p in r2q}
            try:
                md = a.get_tag("MD"); nm = int(a.get_tag("NM"))
            except KeyError:
                md, nm = None, None
            mism = md_mis(md) if (md and not md.isdigit()) else []
            abs_mis = [(a.reference_start + o, rb) for o, rb in mism]  # 0-based abs + ref base letter
            cig = a.cigarstring
            print("  b@598=%s MQ=%2d NM=%s cigar=%s md=%s abs_mis(0b,refb)=%s hap=%s" %
                  (base, a.mapping_quality, nm, cig, md, abs_mis, hap))
    bam.close()