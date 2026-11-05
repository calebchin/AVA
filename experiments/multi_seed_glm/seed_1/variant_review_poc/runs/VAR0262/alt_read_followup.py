"""Per-read follow-up for VAR0262: are the 8 alt reads the same damaged reads
carry the adjacent forward-strand mismatches? Do their mates cover the locus
and show REF?"""
import sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM = "chr14"
POS1 = 32742922
POS0 = POS1 - 1
REF, ALT = "C", "T"
NEIGHBOR_SITES = [32742925, 32742926, 32742931]   # fwd-only low-freq mismatch sites from the scan
NEIGHBOR_REGION = (32742915, 32742945)

def base_at(aln, p0):
    if aln.query_sequence is None:
        return None
    for qp, rp in aln.get_aligned_pairs():
        if rp == p0:
            return aln.query_sequence[qp].upper()
    return None

def mate_base_at(bam2, aln, p0):
    try:
        m = next(bam2.mate(aln), None)
    except Exception as e:
        return ("err", str(e))
    if m is None or m.is_unmapped:
        return ("unmapped", None)
    orient = "rev" if m.is_reverse else "fwd"
    b = base_at(m, p0)
    return (orient, b)

bt = bam_access.open_tumor()
bt2 = bam_access.open_tumor()

alt_reads = []
other_fwd = []
tally = {}
for a in bt.fetch(CHROM, POS0, POS0 + 1):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
        continue
    b = base_at(a, POS0)
    rev = bool(a.is_reverse)
    if b is None:
        continue
    tally[(b, "rev" if rev else "fwd")] = tally.get((b, "rev" if rev else "fwd"), 0) + 1
    if b == ALT:
        alt_reads.append(a)
    elif b == REF and not rev:
        other_fwd.append(a)

print("tally:", tally)
print(f"alt reads found: {len(alt_reads)}")
results = []
for a in alt_reads:
    orient, mb = mate_base_at(bt2, a, POS0)
    bq = int(a.query_qualities[POS0 - a.reference_start]) if a.query_qualities else None
    sites = {str(p): base_at(a, p - 1) for p in NEIGHBOR_SITES}
    # count mismatches of this read within +/-15bp vs local per-base majority is heavy;
    # instead report raw bases at neighbor mismatch sites
    try:
        nm = int(a.get_tag("NM"))
    except KeyError:
        nm = None
    print(f"ALT  {a.query_name} start={a.reference_start} bq={bq} NM={nm} mate({orient})@locus={mb} bases@25/26/31={sites}")

# control: 8 random REF forward reads at the locus for comparison
print("REF-forward controls (bases at 25/26/31):")
import itertools
for a in other_fwd[:8]:
    sites = {str(p): base_at(a, p - 1) for p in NEIGHBOR_SITES}
    try:
        nm = int(a.get_tag("NM"))
    except KeyError:
        nm = None
    print(f"REF  {a.query_name} start={a.reference_start} NM={nm} bases@25/26/31={sites}")
bt.close(); bt2.close()