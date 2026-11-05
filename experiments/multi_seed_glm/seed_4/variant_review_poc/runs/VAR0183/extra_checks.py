import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

CHROM, POS = "chr12", 19043925
OFF = POS - 1

def qp_for(r, refpos0):
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == refpos0:
            return qp
    return None

def md_mismatch_positions(r):
    if not r.has_tag("MD"):
        return None
    md = r.get_tag("MD")
    pos = 0
    out = []
    i = 0
    # parse MD: digits, letters, ^..., digits ...
    refpos = r.reference_start
    num = ""
    j = 0
    while j < len(md):
        c = md[j]
        if c.isdigit():
            num += c
        else:
            if num:
                refpos += int(num)
                num = ""
            if c == "^":
                j += 1
                d = ""
                while j < len(md) and md[j].isalpha():
                    d += md[j]
                    j += 1
                refpos += len(d)
                continue
            # single base mismatch
            if abs(refpos - OFF) <= 10:
                qp = qp_for(r, refpos)
                out.append((refpos + 1, c, r.query_sequence[qp] if qp is not None else None, r.query_qualities[qp] if qp is not None else None))
            refpos += 1
        j += 1
    return out

def scan(name):
    h = open_tumor() if name == "T" else open_normal()
    reads = list(h.fetch(CHROM, OFF - 40, OFF + 40))
    print(f"=== {name} ===")
    alt_reads = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        qp = qp_for(r, OFF)
        if qp is not None:
            b = r.query_sequence[qp]
            if b.upper() != "T":
                alt_reads.append(r)
    print("alt-ish reads:", len(alt_reads))
    frags = collections.defaultdict(list)
    for r in alt_reads:
        frags[r.query_name].append(r)
    print("distinct query_names (fragments):", len(frags))
    for qn, rs in frags.items():
        r = rs[0]
        md = md_mismatch_positions(r)
        print(f"name={qn} start={r.reference_start+1} end={r.reference_end} strand={'-' if r.is_reverse else '+'} dup={r.is_duplicate} mq={r.mapping_quality} nreads={len(rs)} md_mm={md}")

def window_mm_history(name):
    print(f"=== background NM==0 rate {name} ===")
    h = open_tumor() if name == "T" else open_normal()
    reads = list(h.fetch(CHROM, OFF - 100, OFF + 100))
    nm0 = sum(1 for r in reads if not (r.is_secondary or r.is_supplementary or r.is_unmapped) and r.has_tag("NM") and r.get_tag("NM") == 0)
    prim = sum(1 for r in reads if not (r.is_secondary or r.is_supplementary))
    print("primary:", prim, "NM0:", nm0)

for name in ["T", "N"]:
    scan(name)
    window_mm_history(name)