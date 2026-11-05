import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

pos0 = 105325197 - 1
def inspect(fh, name):
    print(f"== {name} ==")
    for r in fh.fetch("chr10", pos0, pos0+1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        pos, ref_i, q_i = r.reference_start, 0, 0
        base_at = None; other_mm = []
        for op, ln in r.cigartuples:
            if op in (4,): q_i += ln; continue
            if op in (5,1,2): pass
            if op == 0:  # M
                for k in range(ln):
                    rp = pos + ref_i; qp = q_i + k
                    if rp == pos0:
                        base_at = (seq[qp], r.query_qualities[qp])
                    elif rp >= pos0-50 and rp <= pos0+50:
                        # compare to reference later; just record mismatches via r.get_tags? use MD
                        pass
                ref_i += ln; q_i += ln
            elif op == 1: q_i += ln
            elif op == 2: ref_i += ln
        md = None
        for t in r.get_tags():
            if t[0] == "MD": md = t[1]
        # MD: mismatches relative to ref
        md_pos = []
        n = 0; cur = ""
        for ch in (md or ""):
            if ch.isdigit(): cur += ch; n += int(cur); cur = ""
            else:
                md_pos.append(pos + n); cur = ""
                n += 1; cur = ""
        mm_here = pos0 in md_pos
        mm_other = [p - pos0 for p in md_pos if p != pos0 and abs(p - pos0) <= 100]
        print(f"{name} strand={'+' if r.is_forward else '-'} start={r.reference_start+1} end_dist={min(r.reference_end-1-pos0, pos0-(r.reference_start))} base={base_at} md={md} mism_here={mm_here} other_mm_rel={mm_other} nm={r.get_tag('NM') if r.has_tag('NM') else None}")
    fh.close()

inspect(open_tumor(), "tumor_A")
inspect(open_normal(), "normal_G")
