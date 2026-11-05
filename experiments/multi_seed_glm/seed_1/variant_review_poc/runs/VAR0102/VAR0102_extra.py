"""Custom add-on checks for VAR0102 (chr6:155085331 G>A):
- flanking sequence context from ALT reads (homopolymer/repeat check)
- per-read mismatches near the site (window +/-10bp) on alt reads
- overlapping-mate check on alt reads
- normal pileup at site with low-BQ breakdown
Run with -I, venv python, from this directory.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr6", 155085331, "G", "A"
POS0 = POS - 1  # 0-based

def read_matches(refseq, read):
    """Return list of mismatch positions (ref coords) for a read relative to given ref window."""
    mism = []
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        r = read.query_sequence[qp]
        x = refseq[rp]
        if r.upper() != x.upper():
            mism.append((rp + 1, r, x, read.query_qualities[qp]))
    return mism

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

# reference window from tumor header/ref
tf = open_tumor()
win_s, win_e = POS0 - 60, POS0 + 60
refseq = tf.fetch(CHROM, win_s, win_e).strip().upper() if False else None
# build reference via a fully-matching read's MD or from pileup; simpler: use one high-quality ref read + get_aligned_pairs
# Instead fetch reference from the file's reference (if CRAM needs ref, pysam handles via header)
try:
    refseq = tf.fetch(CHROM, win_s, win_e, reference_name=None)
    refseq = tf.fetch_reference if False else None
except Exception:
    refseq = None

if refseq is None:
    # reconstruct reference from read pairs (get_aligned_pairs gives ref pos; use MD tags instead)
    refseq = None

# Use MD tag of a read to get reference around site
ref_context = None
for rd in tf.fetch(CHROM, POS0 - 5, POS0 + 5):
    if rd.has_tag("MD"):
        # crude reconstruction: use query only if no mismatch near site -> query base at ref pos == ref base
        pass

# Straightforward: get the reference base context from the read at site using aligned pairs + MD
# We'll reconstruct reference window = for each read, aligned pairs with matches_only, take base where NM==0 near site.
# Simpler approach: assume ref base at site is REF (G); inspect flanks from alt reads' queries at ref positions.
def flank_from_read(read):
    seq = read.query_sequence
    quals = read.query_qualities
    res = {}
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        res[rp] = (seq[qp], quals[qp])
    left = "".join(res.get(POS0 - d, ("N",))[0][0] for d in range(10, 0, -1))
    v = res.get(POS0, ("N", None))
    right = "".join(res.get(POS0 + d, ("N",))[0][0] for d in range(1, 11))
    return left, v, right

tumor = open_tumor() if False else tf
alt_reads, ref_reads = [], []
for rd in tumor.fetch(CHROM, POS0, POS0 + 1):
    if rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
        continue
    base = None
    for qp, rp in rd.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            base = rd.query_sequence[qp]
            break
    if base is None:
        continue
    if base.upper() == ALT:
        alt_reads.append(rd)
    elif base.upper() == REF:
        ref_reads.append(rd)

out["n_alt_reads"] = len(alt_reads)
alt_ctx = [flank_from_read(r) for r in alt_reads]
out["alt_flanks"] = [{"left": l, "variant_base": v[0], "vq": v[1], "right": rr} for l, v, rr in alt_ctx]

# per-read mismatches within +/-15 bp on alt reads (needs reference; use MD-free approach:
# compare each read against the consensus of ref reads around site)
consensus = {}
import collections
for rp in range(win_s, win_e):
    b = collections.Counter()
    for rd in ref_reads:
        for qp, r0 in rd.get_aligned_pairs(matches_only=True):
            if r0 == rp:
                b[rd.query_sequence[qp].upper()] += 1
                break
    if b:
        consensus[rp] = b.most_common(1)[0][0]

alt_mm_near = []
for rd in alt_reads:
    mism = []
    for qp, rp in rd.get_aligned_pairs(matches_only=True):
        if abs(rp - POS0) <= 15 and rp in consensus:
            q = rd.query_sequence[qp].upper()
            if q != consensus[rp]:
                mism.append((rp + 1, q, consensus[rp], rd.query_qualities[qp]))
    alt_mm_near.append({"qname": rd.query_name, "mate": (rd.next_reference_start + 1) if rd.next_reference_start >= 0 else None,
                        "mism_near": mism})

out["alt_read_mism_near"] = alt_mm_near

# mates of alt reads: check the mate also covers the site (overlap support)
mate_cov = []
for rd in alt_reads:
    mrn = rd.next_reference_start + 1 if rd.next_reference_start >= 0 else None
    mplen = rd.query_length
    covers = bool(mrn is not None and abs(mrn - POS) < mplen)
    mate_cov.append(covers)
out["alt_mate_covers_site"] = mate_cov

# normal pileup low-BQ breakdown
norm = open_normal()
p = norm.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", min_base_quality=0)
rec = next(iter(p), None)
if rec:
    bc = collections.Counter()
    lowbq = collections.Counter()
    for pr in rec.pileups:
        if pr.is_del or pr.is_refskip:
            bc["del"] += 1
            continue
        q = pr.alignment.query_sequence[pr.query_position].upper()
        bq = pr.alignment.query_qualities[pr.query_position]
        bc[q] += 1
        if bq < 25:
            lowbq[q] += 1
    out["normal_basecounts_minbq0"] = dict(bc)
    out["normal_lowBQ_lt25"] = dict(lowbq)

print(json.dumps(out, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0102/extra_context.json", "w") as f:
    json.dump(out, f, indent=2)