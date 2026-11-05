import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1

def analyze(bam, label):
    alt_reads, ref_reads = [], []
    for r in bam.fetch(CHROM, POS0, POS1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find alignment position of POS0 within read
        refpos = None
        for rp, qpos in r.get_aligned_pairs(matches_only=False):
            if rp == POS0:
                refpos = qpos
                break
        if refpos is None:
            continue
        base = seq[refpos]
        rec = {
            "base": base,
            "bq": qual[refpos],
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "start": r.reference_start,
            "is_reverse": r.is_reverse,
        }
        (alt_reads if base == "A" else ref_reads).append(rec)

    out = {"label": label, "alt_n": len(alt_reads), "ref_n": len(ref_reads)}
    nm_alt = collections.Counter(x["nm"] for x in alt_reads)
    nm_ref = collections.Counter(x["nm"] for x in ref_reads)
    out["alt_nm_hist"] = dict(nm_alt)
    out["ref_nm_hist"] = dict(sorted(nm_ref.items()))
    # mismatch positions on alt reads: walk cigars, list ref positions != ref base
    # instead: use bam comparison viaNM only + get mismatch profile via pileup over window
    starts = sorted(x["start"] for x in alt_reads)
    out["alt_distinct_starts"] = len(set(starts))
    out["alt_strand"] = collections.Counter("fwd" if not x["is_reverse"] else "rev" for x in alt_reads)
    print(out)
    return out

def mismatch_window(bam, label, lo, hi):
    """Per-read count of mismatches in window [lo,hi) for reads overlapping the variant."""
    prof = collections.defaultdict(list)
    for r in bam.fetch(CHROM, lo, hi):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        pairs = r.get_aligned_pairs()
        # base at variant
        b0 = None
        for rp, qp in pairs:
            if rp == POS0:
                b0 = r.query_sequence[qp] if qp is not None else None
                break
        if b0 is None:
            continue
        mm = []
        for rp, qp in pairs:
            if rp is not None and qp is not None and rp is not POS0:
                if r.query_sequence[qp] != r.get_reference_sequence(rp) if False else False:
                    pass
        # use reference fetch for true comparison
    # simpler: compare read seq to reference sequence fetched once
    refseq = bam.get_reference_sequence if hasattr(bam, "get_reference_sequence") else None
    return None

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
analyze(bt, "tumor")
analyze(bn, "normal")

# True per-position mismatch profile: compare read bases to references
import pysam
def mm_profile(bam, label, lo, hi):
    ref = bam.get_reference_sequence()
    # get reference for region
    reg = bam.fetch(CHROM, lo, hi).reference_id
    counts = collections.Counter()
    per_read_extra = collections.Counter()
    # fetch full reads overlapping window center to classify
    for r in bam.fetch(CHROM, POS0 - 200, POS1 + 200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        # determine base at variant
        q0 = None
        for rp, qp in r.get_aligned_pairs():
            if rp == POS0:
                q0 = qp
                break
        if q0 is None:
            continue
        base = r.query_sequence[q0]
        # count mismatches across full aligned part, excluding variant pos
        mm_positions = []
        for rp, qp in r.get_aligned_pairs():
            if rp is None or qp is None:
                continue
            if rp == POS0:
                continue
            # reference base at rp
            rb = ref[rp] if rp < len(ref) else None
            if rb and rb.upper() != r.query_sequence[qp].upper():
                mm_positions.append(rp)
        grp = "alt" if base == "A" else "ref"
        per_read_extra[(grp, len(mm_positions))] += 1
        for p in mm_positions:
            counts[(grp, "base", p)] += 1
    print(f"--- {label} mismatch profile in +/-200bp ---")
    print("per-read mismatch counts:", dict(per_read_extra))
    # top repeated mismatch positions per group
    for grp in ("alt", "ref"):
        top = sorted(((p, c) for (g, t, p), c in counts.items() if g == grp and t == "base"),
                     key=lambda x: -x[1])[:8]
        print(grp, "top recurring mismatch positions:", top)

import pysam.fastsq  # noqa
# reference sequence access: need fasta. Use bam.references? Use .get_reference_sequence
try:
    mm_profile(bt, "tumor", POS0-200, POS1+200)
    mm_profile(bn, "normal", POS0-200, POS1+200)
except Exception as e:
    print("mm_profile failed:", type(e).__name__, e)
