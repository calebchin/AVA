import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
import re

POS = 140125683

fh = open_tumor()
def parse_md(md):
    """Return list of (refpos_1based, altbase) mismatches from MD tag."""
    out = []
    rp = None  # unknown start; we track relative offsets with read start
    return md

def md_mismatch_positions(md):
    positions = []
    # tokens: numbers = matches, letters = mismatch bases, ^[ACGT]+ = deletion
    pos = 0  # running ref offset from read start (0-based)
    for m in re.finditer(r"(\d+)|(\^[ACGTN]+)|([ACGTN])", md):
        tok = m.group(0)
        if m.group(1):
            pos += int(tok)
        elif m.group(2):
            pos += len(tok) - 1
        else:
            positions.append(pos)  # offset 0-based from read start
            pos += 1
    return positions

alts, refs = [], []
for r in fh.fetch("chr7", POS - 200, POS + 200):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    rp = r.get_reference_positions()
    if not rp or rp[0] > POS - 1 or rp[-1] < POS - 1:
        continue
    idx = rp.index(POS - 1)
    b = r.query_sequence[idx]
    md = r.get_tag("MD") if r.has_tag("MD") else None
    rec = (r, idx, b, md)
    (alts if b == "G" else refs).append(rec)

print("alts=%d refs=%d  MD present on %d/%d reads" % (len(alts), len(refs), sum(1 for _,_,_,md in refs+alts if md), len(refs)+len(alts)))
for label, group in (("ALT", alts), ("REF", refs)):
    nms = []
    for r, idx, b, md in group:
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        nms.append(nm if nm is not None else -1)
        if label == "ALT" and md:
            offs = md_mismatch_positions(md)
            print("  ALT read start=%d bq=%d mapq=%d: mismatch offsets=%s -> refpos=%s (variant at %d)" % (
                r.reference_start + 1, int(r.query_qualities[idx]), r.mapping_quality,
                offs, [r.reference_start + 1 + o for o in offs], POS))
    import statistics
    if nms and label == "REF":
        print("  REF NM: median=%s mean=%.2f max=%s (n=%d)" % (
            statistics.median([n for n in nms if n >= 0]),
            sum(nms) / len(nms), max(nms), len(nms)))
fh.close()