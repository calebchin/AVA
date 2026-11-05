import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr7", 147250336  # 1-based
POS0 = POS1 - 1

def fetch(bam, chrom, start0, end0):
    return bam.fetch(chrom, start0, end0)

out = {}

# 1) Local error context in TUMOR: base composition and BQ at +-10bp window,
#    count of non-reference (error) bases near the site by position.
bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def local_errors(bam, label):
    pos_err = collections.defaultdict(collections.Counter)
    bq_by_pos = collections.defaultdict(list)
    base_counts = collections.Counter()
    for r in fetch(bam, CHROM, POS0 - 10, POS0 + 11):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        rp = r.reference_start  # 0-based
        for i, base in enumerate(seq):
            p = rp + i
            if POS0 - 10 <= p <= POS0 + 10:
                pos_err[p - POS0][base] += 1
                try:
                    bq_by_pos[p - POS0].append(qual[i])
                except Exception:
                    pass
        # end
    # report alt-count per offset (offset 0 is variant)
    res = {}
    for off in range(-10, 11):
        c = pos_err.get(off, collections.Counter())
        # need ref base per offset from consensus (most common)
        common, n_common = c.most_common(1)[0] if c else (None, 0)
        totals = sum(c.values())
        alt_here = {b: n for b, n in c.items() if b != common}
        res[off] = {"total": totals, "consensus": common, "nonconsensus": alt_here,
                    "medBQ": sorted(bq_by_pos.get(off, []))[len(bq_by_pos.get(off, []))//2] if bq_by_pos.get(off) else None}
    return res

out["tumor_local"] = local_errors(bt, "tumor")

# 2) Per-alt-read detail in TUMOR: NM tags, BQ of the alt base, other low-BQ mismatches in same reads
alt_detail = []
for r in fetch(bt, CHROM, POS0 - 5, POS0 + 6):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    rp = r.reference_start
    i = POS0 - rp
    if not (0 <= i < len(r.query_sequence)):
        continue
    base = r.query_sequence[i]
    bq = int(r.query_qualities[i]) if r.query_qualities is not None else None
    if base == "T":
        # count other mismatches with low BQ in this read (vs reference start-based naive: use MD if present)
        md = r.get_tag("MD") if r.has_tag("MD") else None
        # naive: count positions within read where BQ < 20
        qual = r.query_qualities
        n_lowbq = sum(1 for q in qual if q < 20)
        alt_detail.append({
            "start": rp, "strand": "+" if not r.is_reverse else "-",
            "bq_alt": bq, "meanBQ_read": sum(qual)/len(qual) if qual is not None else None,
            "n_lowBQ_read": n_lowbq, "readlen": r.query_length,
            "end_dist_left": i, "end_dist_right": r.query_length - 1 - i,
            "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "cigar": r.cigarstring, "mate_off": abs(r.template_length) })
out["tumor_alt_read_detail"] = alt_detail

# 3) NORMAL local depth / consensus at site and +-10
out["normal_local"] = local_errors(bn, "normal")

json.dump(out, sys.stdout, indent=1)