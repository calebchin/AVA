"""Custom VAR0329 context check.

Changes vs shared extractor (noted per prompt):
 1. Pileup of base counts over a +/-10bp window around chr3:116128879 in BOTH
    samples, to see whether a neighboring position also diverges between tumor
    and normal (which would suggest a misalignment block rather than a clean
    single-base change).
 2. Per-alt-read flanking context (offset -6..-1 and +1..+6 relative to the
    variant) for tumor ALT reads, compared against the NORMAL consensus at
    those offsets: agreement means the alt reads carry the same local haplotype
    as the normal except at the variant site (clean SNV signature); systematic
    disagreement would argue for a sequence-context misalignment artifact.
 3. Tumor allele counts at nearby positions split by read strand, to spot an
    artifact that strand-splits at an adjacent base.
Only BAM access via the shared bam_access helper; no other files.
"""
import sys, os, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr3"
POS = 116128879          # 1-based
HALF = 10                # window half width

def pileup_counts(bam, q=0):
    counts = defaultdict(Counter)   # 1-based pos -> base -> count
    start = POS - HALF
    end = POS + HALF
    for read in bam.fetch(CHROM, start - 1, end):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp is None or not (start <= rp <= end):
                continue
            b = seq[qp]
            if read.is_reverse:
                b = b.translate(str.maketrans("ACGTN", "TGCAN"))
            c = counts[rp]
            c[b + "_" + ("+" if not read.is_reverse else "-")] += 1
            c[b] += 1
    return counts, start, end

def consensus_at(counts, rp):
    c = counts.get(rp, Counter())
    bases = [k for k in c if "_" not in k]
    return bases, c[bases[0]] if bases else 0

# --- normal consensus over window
n_counts, s, e = pileup_counts(open_normal())
normal_cons = {}
for rp in range(s, e + 1):
    b, n = consensus_at(n_counts, rp)
    normal_cons[rp] = b[0] if (len(b) == 1 and n >= 5) else None

# --- tumor window pileup
t_counts, s, e = pileup_counts(open_tumor())
window = []
for rp in range(s, e + 1):
    c = t_counts[rp]
    tot = sum(v for k, v in c.items())
    mc = c.most_common(4)
    window.append({
        "pos": rp,
        "total": tot,
        "fwd": sum(v for k, v in c.items() if k.endswith("_+")),
        "rev": sum(v for k, v in c.items() if k.endswith("_-")),
        "top": mc,
        "normal_consensus": normal_cons.get(rp),
    })

# --- per-alt-read context at the SNV (tumor reads that carry G at POS)
off_fwd = defaultdict(Counter)   # offset -> normal-consensus base -> alt-read base
diffs = Counter()
rows = []
for read in open_tumor().fetch(CHROM, POS - 1, POS):
    if read.is_unmapped: continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp != POS:
            continue
        b = read.query_sequence[qp]
        if b != "G":
            continue
        # collect offsets
        if rp == POS and (read.get_aligned_pairs(matches_only=True)):
            seg = {}
            for qp2, rp2 in read.get_aligned_pairs(matches_only=True):
                b2 = read.query_sequence[qp2]
                if read.is_reverse:
                    b2 = b2.translate(str.maketrans("ACGTN", "TGCAN"))
                seg[rp2] = b2
            for off in list(range(-HALF, 0)) + list(range(1, HALF + 1)):
                rp2 = POS + abs(off) if off > 0 else POS - abs(off)
                nc = normal_cons.get(POS + abs(off)) if off > 0 else normal_cons.get(POS + abs(off))
                tc = seg.get(POS + abs(off))
                if nc is not None and tc is not None:
                    offs = abs(off)
                    off_key = offs if not read.is_reverse else -offs
                    off_fwd[off_key][tc + "vs" + nc] += 1
            rows.append({"strand": "+" if not read.is_reverse else "-",
                         "match_context_same": True})

# summarize per-offset agreement with the normal consensus
context = []
for o in sorted(off_fwd):
    c = off_fwd[o]
    tot = sum(c.values())
    same = sum(v for k, v in c.items() if k[0] == k[2])
    context.append({"offset": o, "reads": tot, "agree_with_normal": same,
                    "detail": dict(c)})

out = {"window": window, "alt_read_context_vs_normal": context}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0329/context_check.json", "w") as f:
    json.dump(out, f, indent=1)
for w in window:
    tops = ", ".join(f"{k}:{v}" for k, v in w["top"])
    print(w["pos"], "tot", w["total"], f"f{w['fwd']}/r{w['rev']}", "|", tops,
          "| norm", w["normal_consensus"])
print("--- alt-read context agreement with normal consensus by offset")
for c in context:
    print(c["offset"], f'{c["agree_with_normal"]}/{c["reads"]}', c["detail"])