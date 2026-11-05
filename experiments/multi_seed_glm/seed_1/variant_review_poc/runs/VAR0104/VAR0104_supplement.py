#!/usr/bin/env python
"""VAR0104 supplemental custom view (local copy, not the shared script).

Extra read-level features around chr16:24926611 G>C:
  * regional noise: per-position non-consensus counts in +/-50bp (tumor vs normal)
  * per-alt-read extra mismatches within +/-50bp window (is NM>1 localized noise?)
  * mate/insert-size sanity for alt reads
  * ref-read background mismatch burden in tumor vs normal
Only reads the two alignment files via bam_access.
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr16", 24926611 - 1
WIN = 50

def window_reads(bam):
    out = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.reference_start is None or POS0 - WIN < aln.reference_start or POS0 + WIN >= (aln.reference_end or 0):
            # keep reads that fully span the window for consensus calc
            pass
        out.append(aln)
    return out

def consensus_profile(reads, lo, hi):
    """consensus base + alt (non-consensus, non-deletion) counts per ref position"""
    cols = {}
    for aln in reads:
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if lo <= rp < hi:
                cols.setdefault(rp, []).append((aln.query_sequence[qp].upper(), int(aln.query_qualities[qp]) if aln.query_qualities else 30))
    prof = {}
    for rp, vals in cols.items():
        n = len(vals)
        counts = {}
        for b, _ in vals:
            counts[b] = counts.get(b, 0) + 1
        cb, cbn = max(counts.items(), key=lambda kv: kv[1])
        prof[rp] = dict(depth=n, cons=cb, cons_frac=cbn / n, noncons=n - cbn)
    return prof

def alt_reads_at_pos(read_set, alt="C", ref="G"):
    res = []
    for aln in read_set:
        if aln.query_sequence is None:
            continue
        base = bq = None
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base = aln.query_sequence[qp].upper()
                if not (aln.is_reverse):
                    pass
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
        if base == alt:
            res.append(aln)
    return res

def extra_mismatch_counts(aln, prof, lo, hi):
    """count positions in window where this read disagrees with consensus (excluding POS0)"""
    xs = []
    if aln.query_sequence is None:
        return None
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if lo <= rp < hi and rp != POS0 and rp in prof:
            b = aln.query_sequence[qp].upper()
            if b != prof[rp]["cons"] and b[0] not in "N":
                xs.append(rp - POS0)
    return xs

bam = bam_access.open_tumor()
t_reads = window_reads(bam)
bt = bam_access.open_normal if False else None
bam.close()

bn = bam_access.open_normal()
n_reads = window_reads(bn)
bn.close()

# consensus from BOTH samples' reads pooled (stable), then measure noise per sample
pooled = t_reads + n_reads
prof = consensus_profile(pooled, POS0 - WIN, POS0 + WIN + 1)

def noise(reads):
    xs = [extra_mismatch_counts(a, prof, POS0 - WIN, POS0 + WIN + 1) for a in reads]
    xs = [x for x in xs if x is not None]
    counts = [len(x) for x in xs]
    return dict(n=len(xs), median=st.median(counts) if counts else None,
                mean=round(st.mean(counts), 3) if counts else None,
                max=max(counts) if counts else None,
                lt2=sum(1 for c in counts if c < 2))

tn = noise([a for a in t_reads if sum(1 for q, r in a.get_aligned_pairs(matches_only=True) if r == POS0) > 0] if False else t_reads)
# restrict to reads actually spanning POS0
def spanning(reads):
    out = []
    for a in reads:
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                out.append(a); break
    return out

t_span = spanning(t_reads); n_span = spanning(n_reads)
t_alt = alt_reads_at_pos(t_span)

report = dict(
    window_bp=WIN,
    tumor_spans=tn,
    normal_spans=noise(n_span),
    tumor_alt_reads=len(t_alt),
    tumor_alt_extra_mism=[sorted(extra_mismatch_counts(a, prof, POS0 - WIN, POS0 + WIN + 1) or []) for a in t_alt],
    pos_profile=prof.get(POS0),
    neighbors_lowconf={rp - POS0: d for rp, d in sorted(prof.items())
                       if abs(rp - POS0) <= 30 and d["cons_frac"] < 0.90 and rp != POS0},
    tumor_alt_mate_info=[
        dict(isize=aln.template_length, mate_pos=aln.next_reference_start, prop=aln.is_proper_pair)
        for aln in t_alt],
)
out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0104/evidence.json"
with open(out) as fh:
    ev = json.load(fh)
ev["supplement_tumor_normal_window"] = report
with open(out, "w") as fh:
    json.dump(ev, fh, indent=2)
print(json.dumps({k: v for k, v in report.items() if k != "pos_profile"}, indent=2))
print("POS profile:", report["pos_profile"])