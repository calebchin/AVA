import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

POS0 = 32260558 - 1

def mm_positions(al):
    # use MD tag if present
    if al.has_tag("MD"):
        refpos = al.reference_start
        md = al.get_tag("MD")
        import re
        out = []
        num = ""
        i = 0
        md = md
        # parse MD: numbers (ref matches), letters (MM ref), ^del
        idx = 0
        cur = refpos
        readmismatch = []
        readidx = 0
        for m in re.finditer(r"(\d+)|(\^[A-Z]+)|([A-Z])", md):
            tok = m.group(0)
            if tok[0] == "^":
                cur += len(tok) - 1
            elif tok[0].isdigit():
                cur += int(tok)
                readidx += int(tok)
            else:
                for j, c in enumerate(tok):
                    mm_ref = cur + j
                    if abs(mm_ref - POS0) <= 30:
                        readmismatch.append((mm_ref + 1, c))
                    readidx += 1
                cur += len(tok)
        return readmismatch
    return None

for name, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    print(f"==== {name}: mismatches within +-30bp of 32260558 (per read, MD-based) ====")
    for al in bam.fetch("chr9", POS0 - 60, POS0 + 60):
        if not al.is_proper_pair or al.is_secondary or al.is_supplementary or al.is_duplicate:
            continue
        if al.mapping_quality < 20:
            continue
        # skip if read does not cover site
        pos = al.reference_start
        covered = False
        for qp, rp in al.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                covered = True
                break
        if not covered:
            continue
        mms = mm_positions(al)
        has_del = "1D" in al.cigarstring
        mmstr = ",".join(f"{p}{''.join(b)}" for p, b in (mms or []))
        print(f"  start={al.reference_start} strand={'+' if not al.is_reverse else '-'} del={'Y' if has_del else 'n'} MM@pos: {mmstr if mmstr else '(none in window)'} cig={al.cigarstring}")
