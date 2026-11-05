"""Follow-up for VAR0036: quantify A-transversion error clusters around the site."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 67167174, "C", "A"
POS0 = POS1 - 1
W = 100

bam = bam_access.open_tumor()
# consensus ref across window
import statistics
refseq = ["N"] * (2 * W + 1)
cols = {}
for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                      stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    off = col.reference_pos - POS0 + W
    counts = collections.Counter()
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        counts[a.query_sequence[pr.query_position].upper()] += 1
    cols[col.reference_pos] = counts
    if 0 <= off < len(refseq) and counts:
        refseq[off] = counts.most_common(1)[0][0]
refseq = "".join(refseq)
print("consensus window built; site base =", refseq[W])

# per-position non-consensus counts in tumor (primary only)
print("\npositions with >=2 discordant primary reads in +/-100bp (pos, ref, counts):")
for p in range(POS0 - W, POS0 + W + 1):
    c = cols.get(p)
    if not c:
        continue
    top_base, top_n = c.most_common(1)[0]
    tot = sum(v for b, v in c.items() if not (b == top_base and False))
    tot = sum(c.values())
    disc = {b: n for b, n in c.items() if b != top_base}
    if sum(disc.values()) >= 2:
        print(f"  {p+1} ref={top_base} depth={tot} discordant={disc}")

# read-level: how many primary reads carry >=2 A-type transversions in the window
def read_errors():
    out = []
    for a in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if not a.cigartuples or any(op != 0 for op, l in a.cigartuples):
            out.append((a, None))
            continue
        rp = a.get_reference_positions()
        errs_to_A = []
        for pi, qi in enumerate(rp):
            if not (POS0 - W <= pi <= POS0 + W):
                continue
            rb = refseq[pi - POS0 + W]
            qb = a.query_sequence[qi].upper()
            bq = int(a.query_qualities[qi])
            if rb != qb and qb == "A":
                errs_to_A.append((pi + 1, rb, bq))
        out.append((a, errs_to_A))
    return out

rd = read_errors()
n_with = [(a, e) for a, e in rd if e is not None and len(e) >= 2]
n_cov = [(a, e) for a, e in rd if e is not None]
n_nocig = sum(1 for a, e in rd if e is None)
print(f"\ntumor primary reads fully spanning window: {len(n_cov)} (+{n_nocig} with indels/uncertain)")
print(f"reads with >=2 A-transversions in window: {len(n_with)}")
for a, e in n_with:
    tag = "ALT" if a.query_sequence is not None else "?"
    try:
        qpos = a.get_reference_positions().index(POS0)
        site_b = a.query_sequence[qpos].upper()
        site_q = int(a.query_qualities[qpos])
    except ValueError:
        site_b, site_q = None, None
    print(f"  {'ALT' if site_b == ALT else 'ref'} read start={a.reference_end} nERR={len(e)} errs={e[:6]}{'...' if len(e)>6 else ''}")
# how many NON-alt reads carry >=1 A-error
alt_names = set()
nonalt_1err = 0
nonalt_0err = 0
for a, e in n_cov:
    try:
        qpos = a.get_reference_positions().index(POS0)
        site_b = a.query_sequence[qpos].upper()
    except ValueError:
        continue
    if site_b == ALT:
        continue
    if e:
        nonalt_1err += 1
    else:
        nonalt_0err += 1
print(f"non-alt spanning reads: 0 A-errors={nonalt_0err}, >=1 A-error={nonalt_1err}")
# same for normal
bam.close()
bam = bam_access.open_normal()
rd2 = []
for a in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
        continue
    if not a.cigartuples or any(op != 0 for op, l in a.cigartuples):
        continue
    rp = a.get_reference_positions()
    errs = [pi + 1 for pi, qi in enumerate(rp)
            if POS0 - W <= pi <= POS0 + W and a.query_sequence[qi].upper() == "A"
            and refseq[pi - POS0 + W] != a.query_sequence[qi].upper()]
    rd2.append(errs)
print(f"normal primary spanning reads: {len(rd2)}, with >=2 A-errors: {sum(1 for e in rd2 if len(e)>=2)}, >=1: {sum(1 for e in rd2 if len(e)>=1)}")
bam.close()