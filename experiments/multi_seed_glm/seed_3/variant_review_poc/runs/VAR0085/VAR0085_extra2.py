import re
import statistics
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 39329718, "A", "T"
LOCUS = POS - 1


def md_mismatch_positions(read):
    """Reference positions (0-based) of mismatched alngined bases from MD tag."""
    md = read.get_tag("MD") if read.has_tag("MD") else None
    if md is None:
        return []
    pos = read.reference_start
    out = []
    num = 0
    for tok in re.findall(r"\d+|[ACGTacgtN^]+", md):
        if tok[0].isdigit():
            pos += int(tok)
        elif tok[0] == "^":
            pos += len(tok) - 1
        else:
            for i, c in enumerate(tok):
                out.append(pos)
                pos += 1
    return out


def summarize(handle, sample):
    ref_nm, alt_nm = [], []
    ref_near, alt_near = [], []
    alt_window_mm = []  # mismatches in 30bp window incl locus
    for read in handle.fetch(CHROM, LOCUS, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        b = None
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == LOCUS:
                b = read.query_sequence[qp]
                break
        if b is None:
            continue
        mism = md_mismatch_positions(read)
        near = sum(1 for rp in mism if abs(rp - LOCUS) <= 30 and rp != LOCUS)
        win = sum(1 for rp in mism if abs(rp - LOCUS) <= 30)
        if b == REF and nm is not None:
            ref_nm.append(nm)
            ref_near.append(near)
        elif b == ALT and nm is not None:
            alt_nm.append(nm)
            alt_near.append(near)
            alt_window_mm.append(win)
    print(f"== {sample} ==")
    for name, nms, nears in (("ref", ref_nm, ref_near), ("alt", alt_nm, alt_near)):
        if nms:
            print(f"  {name}: n={len(nms)} NM med={statistics.median(nms)} mean={sum(nms)/len(nms):.2f} "
                  f"max={max(nms)} | NMexcl-variant med={statistics.median([x-1] if False else nms)}")
    if alt_near:
        print(f"  alt: near-mismatch(30bp, excl locus) mean={sum(alt_near)/len(alt_near):.2f} "
              f"max={max(alt_near)}; window-incl: mean={sum(alt_window_mm)/len(alt_window_mm):.2f} "
              f"dist={sorted(alt_window_mm)}")
    print(f"  ref: near-mismatch(30bp) mean={sum(ref_near)/max(1,len(ref_near)):.2f} "
          f"max={max(ref_near) if ref_near else 0}")


for h, s in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    summarize(h, s)
    h.close()