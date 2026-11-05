"""VAR0307 custom context checks:
1. Flanking window (pos-60..pos+60): tumor vs normal mismatch profile at each base
   (using normal consensus as reference proxy), to detect a cluster of neighboring
   differences (misalignment/haplotype-shift signature) vs an isolated SNV.
2. Fragment-level support: for fragments overlapping the locus, count mates both
   supporting alt vs split.
3. Insert-size / proper-pair stats for alt reads.
"""
import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS = "chr3", 127405597
W = 60
lo, hi = POS - 1 - W, POS - 1 + W  # 0-based inclusive window


def pileup_mismatches(bam):
    """per window-position: dict base -> [count, sum_bq], plus reads overlapping"""
    cols = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
    for p in bam.pileup(CHROM, lo, hi + 1, truncate=False, stepper="nofilter",
                        min_base_quality=0, max_depth=10000):
        qpos = p.reference_pos
        if not (lo <= qpos <= hi):
            continue
        for pr in p.pileups:
            if pr.alignment.is_unmapped or pr.alignment.is_duplicate or \
               pr.alignment.is_secondary or pr.alignment.is_supplementary:
                continue
            if pr.is_del or pr.is_refskip:
                continue
            seq = pr.alignment.query_sequence
            qual = pr.alignment.query_qualities
            b = seq[pr.query_position]
            bq = int(qual[pr.query_position]) if qual is not None else 0
            cols[qpos][b][0] += 1
            cols[qpos][b][1] += bq
    return cols


print("=== tumor window pileup (base:count) at positions with non-A majority or depth<80% of max ===")
ct = pileup_mismatches(open_tumor())
cn = pileup_mismatches(open_normal())

max_t_depth = max(sum(v[0] for v in ct[p].values()) for p in ct) if ct else 0
max_n_depth = max(sum(v[0] for v in cn[p].values()) for p in cn) if cn else 0
print(f"tumor_max_window_depth={max_t_depth} normal_max_window_depth={max_n_depth}")

print(f"total window positions tumor={len(ct)} normal={len(cn)}")
for p in sorted(set(list(ct.keys()) + list(cn.keys()))):
    if not (lo <= p <= hi):
        continue
    tn = sum(v[0] for v in ct[p].values())
    nn = sum(v[0] for v in cn[p].values())
    tv = dict((b, c[0]) for b, c in ct[p].items()) if ct.get(p) else {}
    nv = dict((b, c[0]) for b, c in cn[p].items()) if cn.get(p) else {}
    tmaj = (max(tv.items(), key=lambda x: x[1])[0] if tv else ".")
    nmaj = (max(nv.items(), key=lambda x: x[1])[0] if nv else ".")
    # flag if tumor/normal majorities disagree, or coverage collapse in tumor
    if tmaj != nmaj or tn < 0.9 * max_t_depth or nn < 0.9 * max_n_depth:
        print(f"pos1based={p+1} tdepth={tn} t={tv} | ndepth={nn} n={nv}")

# fragment-level support at the locus
print("\n=== fragment-level support at locus ===")
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    frag = {}
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        key = (r.query_name, r.is_read1)
        if r.is_duplicate:
            frag.setdefault(key, "d")  # mark dup presence but keep
            continue
        if r.is_unmapped:
            continue
        b = "D" if r.is_unmapped else None
        if r.mapping_quality < 10:
            frag.setdefault(("lowMQ", r.query_name), "lowmq")
            continue
        # base at POS (1-based -> index POS-1 in reference coords)
        base = "?"
        for qs, qe in r.get_aligned_pairs(with_seq=False):
            pass
        # simpler: use get_coordinates
        bp = None
        gp = r.get_aligned_pairs(matches_only=False)
        for rq, qq in gp:
            if rq == POS - 1 and qq is not None:
                bp = qq
                break
        if bp is None:
            b = "del/skip"
        else:
            b = r.query_sequence[bp]
        frag.setdefault((r.query_name, r.is_read1), b)
    counts = collections.Counter(v for v in frag.values() if isinstance(v, str) and len(v) == 1)
    dupish = sum(1 for v in frag.values() if v == "d")
    print(f"{name}: fragments(unique read1/read2 keys)={len(frag)} bases={dict(counts)} dupkeys={dupish}")
    # mates of same query_name
    per_name = collections.defaultdict(list)
    for (qn, r1), v in frag.items():
        if isinstance(v, str) and len(v) == 1:
            per_name[qn].append(v)
    both = sum(1 for v in per_name.values() if len(v) == 2 and all(x == "C" for x in v))
    split = sum(1 for v in per_name.values() if len(v) == 2 and not all(x == v[0] for x in v))
    print(f"   {name}: qnames with 2 observed mates={len(per_name)} both-C={both} mate-disagree(split)={split}")

# insert sizes of tumor alt reads overlapping locus
bam = open_tumor()
ins = []
for r in bam.fetch(CHROM, POS - 1, POS):
    if not r.is_unmapped and not r.is_secondary and not r.is_supplementary \
       and not r.is_duplicate and not r.mate_is_unmapped:
        ins.append(abs(r.template_length))
if ins:
    ins_abs = sorted(abs(i) for i in ins)
    print(f"tumor insert sizes: n={len(ins_abs)} med={statistics.median(ins_abs)} "
          f"min={ins_abs[0]} max={ins_abs[-1]} ")