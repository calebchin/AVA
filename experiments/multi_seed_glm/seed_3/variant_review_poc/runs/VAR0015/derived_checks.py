"""Derived features for VAR0015: reference context and per-read mismatch clustering
around the locus in a +/-40bp window (tumor alt reads vs ref reads).
Only extra output beyond evidence.json; reads fetched via shared bam_access helper.
"""
import json, os, sys
import pysam

SCRIPTS_DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS_DIR)
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0015")
import bam_access

CHROM, POS, REF, ALT = "chr20", 63405816, "G", "A"
pos0 = POS - 1
WIN = 40

out = {"variant_id": "VAR0015", "derived": "window_mismatch_and_context", "window_bp": WIN}

# reference sequence context +/-25bp for homopolymer/repeat check
tbam = bam_access.open_tumor()
refobj = tbam.get_reference_sequence() if hasattr(tbam, "get_reference_sequence") else None
try:
    refs = tbam.references
    ctx = tbam.fetch(CHROM, pos0 - 25, pos0 + 26)
    refseq = tbam.parent.reference.get_sequence(CHROM, pos0 - 25, pos0 + 26) if hasattr(tbam, "parent") else None
except Exception:
    refseq = None
# simpler: use fasta via pysam reference if bam has one
try:
    fasta = tbam.header  # header check only
except Exception:
    pass

def ref_ctx():
    # Fetch reference bases from the BAM's associated reference via alignment file's .get_reference_sequence? use pysam.Fastafile through bam_access if exposed
    return None

# window read scan: count non-ref mismatches per read at every position in window
def window_scan(bam, name):
    per_read = {}
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        cp = col.reference_pos
        refbase = None
        try:
            refbase = tbam.get_reference_sequence()
        except Exception:
            pass
        # we cannot call "ref base" without a fasta; instead count per-read distinct
        # minor-bases vs the majority base at each column (= misalignment signature)
        from collections import Counter
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            bases.append((aln.query_name, aln.query_sequence[pr.query_position].upper()))
        if not bases:
            continue
        c = Counter(b for _, b in bases)
        maj, majn = c.most_common(1)[0]
        minors = {b: n for b, n in c.items() if b != maj}
        for qname, b in bases:
            d = per_read.setdefault(qname, {"mismatch_cols": 0, "at_alt_col_base": None})
            if cp == pos0:
                d["at_alt_col_base"] = b
            if b != maj and minors:
                d["mismatch_cols"] += 1
    return per_read

t = window_scan(bam_access.open_tumor(), "tumor")
n = window_scan(bam_access.open_normal(), "normal")

def summarize(per_read, tag):
    alt_reads = {k: v for k, v in per_read.items() if v["at_alt_col_base"] == ALT}
    ref_reads = {k: v for k, v in per_read.items() if v["at_alt_col_base"] == REF}
    def mm(ds):
        vals = sorted(v["mismatch_cols"] for v in ds.values())
        return {"n": len(vals), "mismatch_cols_median": vals[len(vals)//2] if vals else None,
                "mismatch_cols_max": vals[-1] if vals else None,
                "mismatch_cols_list": vals[:30]}
    out.setdefault("samples", {})[tag] = {
        "alt_reads_window": mm(alt_reads),
        "ref_reads_window": mm(ref_reads),
        "alt_read_names": sorted(alt_reads.keys())[:10],
    }

summarize(t, "tumor")
summarize(n, "normal")

# reference context: pileup column major bases around locus = de facto reference
tb = bam_access.open_tumor()
start = pos0 - 25
cols = {}
for col in tb.pileup(CHROM, start, pos0 + 26, stepper="nofilter", max_depth=100000, min_base_quality=0):
    cs = [pr.alignment.query_sequence[pr.query_position].upper()
          for pr in col.pileups if pr.query_position is not None and pr.alignment.query_sequence is not None
          and not pr.alignment.is_secondary and not pr.alignment.is_supplementary]
    if cs:
        from collections import Counter
        cols[col.reference_pos] = Counter(cs).most_common(1)[0][0]
ctx = "".join(cols.get(p, "N") for p in range(start, pos0 + 26))
out["ref_context_51bp_center_variant"] = ctx
out["position_of_variant_in_context"] = 25

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0015/derived_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))