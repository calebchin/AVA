"""Custom extra view for VAR0041: per-read mismatches vs local consensus, split by
alt/ref at the site (is there a shared co-mismatch among alt reads = misalignment
signature?), plus local 11bp consensus context. Uses bam_access handles only."""
import sys
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr1", 187660701, "A", "C"
POS0 = POS - 1
W = 30


def run2(fh, label):
    cols = defaultdict(Counter)
    for read in fh.fetch(CHROM, POS0 - W - 1, POS0 + W + 2):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        for (qpos, rpos) in read.get_aligned_pairs(matches_only=True):
            if qpos is None or rpos is None:
                continue
            if POS0 - W <= rpos <= POS0 + W:
                cols[rpos][seq[qpos]] += 1
    consensus = {}
    for r, c in cols.items():
        base, n = c.most_common(1)[0]
        if n >= max(5, 0.5 * sum(c.values())):
            consensus[r] = base
    site_cons = consensus.get(POS0)
    alt_diffs = Counter()
    ref_diffs = Counter()
    n_alt = n_ref = 0
    alt_ref_1 = Counter()  # alt reads: base at site-1 and site+1 context tally
    for read in fh.fetch(CHROM, POS0 - 1, POS0 + 2):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        d = {rpos: seq[qpos] for (qpos, rpos) in read.get_aligned_pairs(matches_only=True)
             if qpos is not None and rpos is not None}
        b = d.get(POS0)
        if b is None or site_cons is None:
            continue
        diffs = [(r - POS0, d[r]) for r in consensus
                 if r in d and d[r] != consensus[r] and r != POS0]
        if b == ALT:
            n_alt += 1
            alt_diffs.update(o for o, _ in diffs)
        else:
            n_ref += 1
            ref_diffs.update(o for o, _ in diffs)
    print(f"== {label} (primary, dup-excluded) ==")
    print("consensus site base:", site_cons, "| alt reads:", n_alt, "| ref reads:", n_ref)
    print("alt-read co-mismatches vs consensus (offset,count), excl site:",
          sorted(((o, n) for o, n in alt_diffs.items() if o != 0), key=lambda x: -x[1])[:8])
    print("ref-read mismatches vs consensus (offset,count):",
          sorted(((o, n) for o, n in ref_diffs.items() if o != 0), key=lambda x: -x[1])[:8])
    ctxl = "".join(consensus.get(POS0 + o, "?") for o in range(-5, 0))
    ctxr = "".join(consensus.get(POS0 + o, "?") for o in range(1, 6))
    print("local 11bp context (5 left | site | 5 right):", ctxl, site_cons, ctxr)


def main():
    run2(open_tumor(), "TUMOR")
    run2(open_normal(), "NORMAL")


main()