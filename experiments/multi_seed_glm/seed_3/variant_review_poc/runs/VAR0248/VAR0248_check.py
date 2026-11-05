import sys, statistics, collections
S = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, S)
from bam_access import open_tumor, open_normal

chrom, pos1, ref, alt = "chr7", 62348498, "C", "T"
p0 = pos1 - 1  # 0-based

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    pile = collections.defaultdict(collections.Counter)
    nms = {"alt": [], "ref": []}
    strand = {"alt": [], "ref": []}
    for r in fh.fetch(chrom, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        pairs = {qp: b for qp, b, *_ in zip(*r.get_aligned_pairs(with_seq=True)) for qp in [0]} if False else None
        # simpler: use query_sequence and aligned pairs
        ap = r.get_aligned_pairs()
        qs = r.query_sequence
        base_at = None
        for read_pos, ref_pos in ap:
            if ref_pos == p0 and read_pos is not None:
                base_at = qs[read_pos]
        if base_at is None:
            continue
        is_alt = (base_at == alt)
        pile[name][base_at] += 1
        grp = "alt" if is_alt else "ref"
        if r.get_tag("NM") if r.has_tag("NM") else 0:
            pass
        nm = r.get_tag("NM") if r.has_tag("NM") else 0
        nms[grp].append(nm)
        strand[grp].append("-" if r.is_reverse else "+")
    print(name, "bases:", dict(pile[name]))
    for g in ("alt", "ref"):
        v = nms[g]
        if v:
            print(f"  {g}: n={len(v)} NM med={statistics.median(v)} mean={round(statistics.mean(v),2)} dist={dict(sorted(collections.Counter(v).items()))} strands={dict(collections.Counter(strand[g]))}")
        else:
            print(f"  {g}: n=0")

# Window check: any other non-reference pileup within +/-100bp in tumor (local artifact/contamination)
fh = open_tumor()
for c in collections.Counter():
    pass
win = 100
altwin = collections.Counter()
for r in fh.fetch(chrom, p0 - win, p0 + win + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    for read_pos, ref_pos in r.get_aligned_pairs():
        if ref_pos is None or read_pos is None:
            continue
        if abs(ref_pos - p0) <= win:
            b = r.query_sequence[read_pos]
            # reference base from md tag would be ideal; approximate: flag bases differing from consensus
            altwin[(ref_pos + 1, b)] += 1
# consensus base per ref_pos
cons = {}
for rp, cnts in collections.Counter(altwin).items():
    pass
per_pos = collections.defaultdict(collections.Counter)
for (rp, b), n in altwin.items():
    per_pos[rp][b] += n
nonref = []
for rp, cnts in sorted(per_pos.items()):
    tot = sum(cnts.values())
    if tot < 20:
        continue
    consb, consn = cnts.most_common(1)[0]
    if consn / tot < 0.9:
        nonref.append((rp, dict(cnts), round(consn / tot, 3)))
print("positions with <90% consensus in +/-100bp:", nonref if nonref else "none")
