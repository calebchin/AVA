import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr5"
POS = 77993444
POS0 = POS - 1

def bases_at(read, positions):
    refs = {}
    for qp, rp in read.get_aligned_pairs():
        if rp in positions:
            refs[rp] = read.query_sequence[qp]
    return refs

for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    reads = [r for r in bam.fetch(CHROM, POS0 - 5, POS0 + 5)
             if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
    print(f"===== {label} =====  reads spanning site: {len(reads)}")
    per_pos = {p: collections.Counter() for p in range(POS0 - 3, POS0 + 4)}
    strand_per_pos = {p: {"+": collections.Counter(), "-": collections.Counter()} for p in per_pos}
    for r in reads:
        bs = bases_at(r, per_pos)
        s = "+" if not r.is_reverse else "-"
        for p, b in bs.items():
            per_pos[p][b] += 1
            strand_per_pos[p][s][b] += 1
    for p in sorted(per_pos):
        d = sum(per_pos[p].values())
        if d:
            print(f"  pos {p + 1} (off {p - POS0:+d}): depth={d} bases={dict(per_pos[p])}")
            for s in "+-":
                c = strand_per_pos[p][s]
                if sum(c.values()):
                    print(f"       strand {s}: {dict(c)}")
    # MD check across spanning reads at variant+1
    tgt1 = POS0 + 1
    md_at_tgt1 = collections.Counter()
    for r in reads:
        md = r.get_tag("MD") if r.has_tag("MD") else None
        if md is None:
            continue
        # does MD list a mismatch at tgt1? walk MD
        i, cur = 0, 0
        mismatch_offsets = []
        while i < len(md):
            c = md[i]
            if c.isdigit():
                cur = cur * 10 + int(c)
                i += 1
                continue
            cur += cur
            break
        # simpler: regex approach
        import re
        cur = 0
        for tok in re.finditer(r"(\d+)|(\^([A-Z]+))|([A-Z])", md):
            if tok.group(1):
                cur += int(tok.group(1))
            elif tok.group(2):
                cur += len(tok.group(3))
            else:
                mismatch_offsets.append(cur)
                cur += 1
        mism_abs = {r.reference_start + o for o in mismatch_offsets}
        md_at_tgt1[tgt1 in mism_abs] += 1
    print("  reads with MD mismatch at variant+1:", dict(md_at_tgt1))
    # NM distribution
    nms = collections.Counter(r.get_tag("NM") if r.has_tag("NM") else None for r in reads)
    print("  NM dist:", dict(sorted(nms.items(), key=lambda kv: (kv[0] is None, kv[0]))))
    bam.close()
print("DONE")