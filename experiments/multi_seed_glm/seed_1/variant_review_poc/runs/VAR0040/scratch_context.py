"""Scratch extra checks for VAR0040 chr14:28473069 C>T.

1) Local sequence context +-12bp (consensus over primary reads with BQ>=20),
   and the exact context around the variant base.
2) NM distribution of ref-supporting reads at the site (tumor + normal).
3) Nearby-mismatch scan: for positions pos-10..pos+10, fraction of primary
   reads disagreeing with the consensus base (does a local cluster of
   mismatches suggest misalignment rather than a clean point SNV?).
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0040")
sys.path.insert(1, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr14", 28473069
REF, ALT = "C", "T"
FLANK = 12

def consensus_window(bam, pos1, half=FLANK):
    lo, hi = pos1 - 1 - half, pos1 - 1 + half
    cols = {}
    for col in bam.pileup(CHROM, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            bq = a.query_qualities[qpos] if a.query_qualities is not None else 0
            if bq < 20:
                continue
            counts[a.query_sequence[qpos].upper()] += 1
        if counts:
            cols[col.reference_pos + 1] = counts
    seq, mismatch_frac = {}, {}
    for p in range(pos1 - half, pos1 + half + 1):
        c = cols.get(p)
        if not c:
            seq[p] = "N"
            mismatch_frac[p] = None
            continue
        total = sum(c.values())
        best, nbest = c.most_common(1)[0]
        seq[p] = best
        # fraction of reads at this position not agreeing with consensus
        mismatch_frac[p] = round(1.0 - nbest / total, 4)
    return seq, mismatch_frac

def nm_of_base_reads(bam, pos1, base):
    pos0 = pos1 - 1
    nms = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.query_sequence[pr.query_position].upper() == base:
                try:
                    nms.append(int(a.get_tag("NM")))
                except KeyError:
                    nms.append(-1)
    return nms

def agg(vals):
    if not vals:
        return None
    vals = sorted(vals)
    import statistics as st
    return dict(n=len(vals), mean=round(st.mean(vals), 2), median=st.median(vals),
                min=vals[0], max=vals[-1])

out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    seq, mm = consensus_window(bam, POS)
    ctx = "".join(seq[p] for p in range(POS - FLANK, POS + FLANK + 1))
    # mark variant position
    marked = ctx[:FLANK] + "(" + REF + "/" + ALT + ")" + ctx[FLANK + 1:]
    out[name] = {
        "context_25bp": ctx,
        "context_marked": marked,
        "cpg_context": seq.get(POS - 1, "?") == "C" or seq.get(POS + 1, "?") == "G",
        "mismatch_frac_window": {str(p): v for p, v in sorted(mm.items()) if v not in (None, 0.0)},
        "ref_read_NM": agg(nm_of_base_reads(bam, POS, REF)),
        "alt_read_NM": agg(nm_of_base_reads(bam, POS, ALT)),
    }
    bam.close()

out["interpretation_keys"] = {
    "context_25bp_window": "POS-12 .. POS+12, POS is index 12 (1-based char 13)",
}
print(out)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")) as f:
    base = __import__("json").load(f)
base["derived_checks"] = out
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json"), "w") as f:
    __import__("json").dump(base, f, indent=2)
print("\nmerged into evidence.json")