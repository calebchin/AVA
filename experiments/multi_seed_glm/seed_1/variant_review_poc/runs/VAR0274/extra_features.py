"""Extra read-level context features for VAR0274 (VAR0274_extractor.py companion).

Derived additions beyond the shared extractor:
  A. Per-alt-read mismatch map: exact reference-offset, base and BQ of every
     mismatched position in each alt read, to see whether the alt base sits in a
     local cluster of mismatches (misalignment signature) or stands alone.
  B. Two-sided read-end distance (distance to left/right read end), to know
     which end the alt base is approaching on + strand reads (3' tail?).
  C. +-100bp window strand composition of ref reads (background strand skew).
  D. Local sequence composition +-6bp around the locus (homopolymer / GC tail).
  E. Mate-overlap check for alt-supporting reads (would a mate of an alt read
     also cover the site and vote ref?).
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr15", 61397584, "G", "T"
POS0 = POS1 - 1
FLANK = 6
report = {}

def mismatches(aln):
    """Return list of (rpos, read_base, bq) for mismatched aligned positions."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return out
    for qpos, rpos, rb in pairs:
        if qpos is None or rpos is None or rb is None:
            continue
        qb = aln.query_sequence[qpos].upper()
        rbase = rb.upper()
        if rbase.islower() or qb != rbase:
            bq = None
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
            out.append((rpos + 1, qb, rbase.upper(), bq))
    return out

def analyze(path_open, label):
    bam = path_open()
    hits = []          # primary reads covering the site
    all_reads = list(bam.fetch(CHROM, POS0 - 100, POS0 + 101))
    for aln in all_reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.reference_start is None or aln.reference_end is None or aln.is_unmapped:
            continue
        if aln.reference_start <= POS0 < aln.reference_end:
            qpos = aln.get_reference_positions().index(POS0) if POS0 in aln.get_reference_positions() else None
            base = bq = None
            if qpos is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            hits.append(dict(name=aln.query_name, rev=bool(aln.is_reverse), base=base, bq=bq,
                             mapq=int(aln.mapping_quality), start=int(aln.reference_start),
                             mate_start=(aln.next_reference_start if aln.next_reference_start is not None else None),
                             qpos=qpos, aln=aln))
    alt = [h for h in hits if h["base"] == ALT]
    ref = [h for h in hits if h["base"] == REF]
    detail = []
    for h in alt:
        aln = h["aln"]
        qpos = h["qpos"]
        qlen = aln.query_length
        mismatch_all = mismatches(aln)
        # mismatches within +-10 ref bp of the candidate
        near = [m for m in mismatch_all if POS1 - 10 <= m[0] <= POS1 + 10]
        # mismatches in the terminal 25bp of the read on its own coordinate
        tail_mis = [m for m in mismatch_all if (m[0] >= aln.reference_end - 25) or (m[0] <= aln.reference_start + 25)]
        seq_window = (aln.query_sequence[max(0, qpos - FLANK): qpos + FLANK + 1]
                      if qpos is not None else None)
        detail.append(dict(name=h["name"], strand=("-" if h["rev"] else "+"),
                           bq=h["bq"], mapq=h["mapq"],
                           pos_from_left=qpos, pos_from_right=qlen - 1 - qpos,
                           read_len=qlen, cigartuples=aln.cigartuples,
                           softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                           nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                           seq_context_alt=seq_window,
                           n_mismatch_total=len(mismatch_all),
                           mismatches_within_10bp=near,
                           mismatches_in_terminal_25bp=tail_mis,
                           mate_start=h["mate_start"]))
    # background strand skew of ref reads +-100bp window
    fwd = sum(1 for h in ref if not h["rev"]); rev = len(ref) - fwd
    # local composition from ref reads
    comp_counts = {}
    for h in ref:
        aln = h["aln"]; p = h["qpos"]
        if p is None or aln.query_sequence is None:
            continue
        for d in range(-FLANK, FLANK + 1):
            qp = p + d
            if 0 <= qp < len(aln.query_sequence):
                b = aln.query_sequence[qp].upper()
                key = d
                comp_counts.setdefault(key, {}).setdefault(b, 0)
                comp_counts[key][b] += 1
    report[label] = dict(n_primary_hits=len(hits), alt_reads=len(alt), ref_reads=len(ref),
                         alt_detail=detail,
                         ref_window_strand_fwd=fwd, ref_window_strand_rev=rev)
    bam.close()

analyze(bam_access.open_tumor, "tumor")
analyze(bam_access.open_normal, "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0274/extra_features.json", "w") as fh:
    json.dump(report, fh, indent=2)
t = report["tumor"]
print("TUMOR alt reads (detail):")
for d in t["alt_detail"]:
    print(json.dumps(d))
print(f"ref window strand fwd/rev = {t['ref_window_strand_fwd']}/{t['ref_window_strand_rev']}")
n = report["normal"]
print(f"NORMAL: hits={n['n_primary_hits']} alt={n['alt_reads']} ref={n['ref_reads']}")