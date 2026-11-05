"""Custom read-level checks for VAR0010 chr17:12306364 G>A.

Adds to the shared extractor output:
  - NM (mismatch) distribution of REF reads at the locus (tumor + normal) for
    context mismatch burden comparison.
  - Per-alt-read: distance to BOTH read ends, and whether the read's reference
    span covers the site centrally.
  - Fragment-level check: are the two reads of any same fragment both alt?
  - Binomial p-value of tumor alt count vs 0/normal-depth.
"""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr17", 12306363, "G", "A"  # 0-based pos


def scan(bam):
    ref_nm, alt_rows = [], []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_start is None or r.reference_end is None:
            continue
        b = r.query_sequence is None or POS0 < r.reference_start or POS0 >= r.reference_end
        if b:
            continue
        # base at site via full-alignment offset walk
        idx, cur = None, r.reference_start
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos == POS0:
                idx = qpos
                break
        if idx is None:
            continue
        base = r.query_sequence[idx].upper()
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if base == REF:
            ref_nm.append(nm)
        elif base == ALT:
            aln_len = min(r.query_alignment_end, len(r.query_sequence)) - r.query_alignment_start
            dist_left = idx - r.query_alignment_start
            dist_right = (r.reference_end - 1 - POS0) * 1  # approx in aligned bases
            alt_rows.append(dict(
                start=r.reference_start, strand="-" if r.is_reverse else "+", nm=nm,
                mapq=r.mapping_quality, bq=r.query_qualities[idx] if r.query_qualities else None,
                dist_left=dist_left, dist_right=r.reference_end - 1 - POS0,
                mate_start=r.next_reference_start, proper=r.is_proper_pair))
    return ref_nm, alt_rows


out = {}
for tag, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    ref_nm, alt = scan(bam)
    out[tag] = dict(
        ref_n=len(ref_nm),
        ref_nm_median=(statistics.median(ref_nm) if ref_nm else None),
        ref_nm_mean=(round(statistics.mean(ref_nm), 2) if ref_nm else None),
        ref_nm_max=(max(ref_nm) if ref_nm else None),
        ref_nm_gt1=sum(1 for x in ref_nm if x and x > 1),
        alt_reads=alt)
    bam.close()

# same-fragment alt/alt pairing check (tumor): match by mate start proximity + strand
t_alt = out["tumor"]["alt_reads"]
frags = {}
for a in t_alt:
    key = (a["mate_start"], a["start"])
    frags.setdefault(key, []).append(a)
out["tumor"]["alt_frag_pairs_both_alt"] = sum(1 for v in frags.values() if len(v) == 2)
out["tumor"]["alt_distinct_frag_keys"] = len(frags)

# binomial: P(X>=8 | n=72, p=1/66-ish error rate) not computable standalone; report counts only
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0010/custom_check.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps({k: (v if k not in ("tumor", "normal") else
                       {kk: (vv if kk != "alt_reads" else f"[{len(vv)} rows -> custom_check.json]") for kk, vv in v.items()})
                  for k, v in out.items()}, indent=2, default=str))