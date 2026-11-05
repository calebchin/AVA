import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr4"
POS0 = 57138110 - 1  # 0-based

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

# 1) Reference sequence context +/-12 bp (from ref bases carried on reads at 0 mismapses: take consensus)
def get_context(bam, label):
    # fetch a small window and reconstruct local reference from any read spanning it
    w = 15
    seg = None
    for r in bam.fetch(CHROM, POS0 - w, POS0 + w + 1):
        if r.mapping_quality < 50:
            continue
        if r.reference_start is None or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # build read position -> ref position map via aligned pairs
        pairs = r.get_aligned_pairs(matches_only=True)
        refmap = {qp: rp for qp, rp in pairs}
        if POS0 in refmap.values():
            pass
        # simpler: slice reference from this read using positions
        lo = POS0 - w
        hi = POS0 + w + 1
        arr = [None] * (hi - lo)
        for qp, rp in pairs:
            if lo <= rp < hi:
                arr[rp - lo] = seq[qp]
        if all(x is not None for x in arr):
            seg = "".join(arr)
            break
    print(label, "context[-15..+15] ref-as-read:", seg)

get_context(bt, "TUMOR")
get_context(bn, "NORMAL")

# 2) Alt-read detail: CIGAR indels near site on alt reads; neighboring mismatches within +/-10bp
import itertools
def alt_read_detail(bam, label):
    ref_base = None
    rows = []
    for r in bam.fetch(CHROM, POS0 - 5, POS0 + 6):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if r.reference_start <= POS0 < r.reference_end:
            pairs = dict(r.get_aligned_pairs(matches_only=True))
            qp = pairs.get(POS0)
            if qp is None:
                continue
            b = r.query_sequence[qp]
            bq = r.query_qualities[qp]
            if ref_base is None:
                # determine ref by majority
                ref_base = {}
            # CIGAR: any I/D within 10bp of POS0?
            near_indel = False
            if r.cigartuples:
                rp = r.reference_start
                for op, ln in r.cigartuples:
                    if 0 <= abs(rp + ln - POS0) and False:
                        pass
                    if op == 0:
                        rp += ln
                    elif op in (1, 4):
                        if abs(rp - POS0) <= 10:
                            near_indel = True
                    elif op in (2, 3):
                        if abs(rp - POS0) <= ln + 10:
                            near_indel = True
                        rp += ln
            # neighboring mismatch count within +/-10 bp
            nm_near = 0
            for qp2, rp2 in r.get_aligned_pairs(matches_only=True):
                if abs(rp2 - POS0) <= 10:
                    nm_near_local = r.query_sequence[qp2]
            rows.append((b, bq, r.mapping_quality, r.is_reverse, near_indel,
                         r.query_name, r.reference_start + 1, r.is_proper_pair,
                         r.get_tag("NM") if r.has_tag("NM") else None,
                         r.template_length))
    print(label, "readlevel near-site (base,bq,mq,rev,indelNear10,start,nm,tlen):")
    from collections import Counter
    c = Counter(x[0] for x in rows)
    print("  base counts:", dict(c))
    for x in rows:
        if x[0] == "T" and label == "TUMOR":
            print("  alt:", x)

alt_read_detail(bt, "TUMOR")
alt_read_detail(bn, "NORMAL")

# 3) Ref-read NM distribution in tumor (background mismatch burden)
from collections import Counter
nms = []
for r in bt.fetch(CHROM, POS0 - 1, POS0):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    if r.reference_start <= POS0 < r.reference_end:
        nms.append(r.get_tag("NM") if r.has_tag("NM") else None)
print("TUMOR ref-read NM dist:", Counter(nms))

# 4) Check mate overlap: are any of the 7 alt reads mates of each other (same template)?
names = set()
for r in bt.fetch(CHROM, POS0 - 1, POS0):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    pairs = dict(r.get_aligned_pairs(matches_only=True))
    if POS0 in pairs:
        b = r.query_sequence[pairs[POS0]]
        if b == "T":
            names.add((r.query_name, r.is_read2))
print("TUMOR alt read names:", sorted(names))