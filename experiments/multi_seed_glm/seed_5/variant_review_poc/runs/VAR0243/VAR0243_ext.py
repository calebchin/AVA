import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr20", 40726689, "C", "T"
pos0 = POS - 1

def per_read(fh, label):
    rows = []
    for r in fh.fetch(CHROM, pos0, pos0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        # aligned position -> query index
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp == pos0:
                qpos = qp
                break
        if qpos is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        base = seq[qpos] if qpos is not None else None
        bq = qual[qpos] if qpos is not None and qual is not None else None
        rl = r.query_length
        # read length on this alignment
        alen = r.infer_read_length()
        end_dist = min(qpos, alen - 1 - qpos)
        rows.append({
            "sample": label, "name": r.query_name, "flag": r.flag,
            "start": r.reference_start + 1, "len": alen, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "base": base, "bq": bq,
            "qidx": qpos, "alen": alen, "end_dist": end_dist,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        })
    return rows

all_rows = per_read(open_tumor(), "tumor") + per_read(open_normal(), "normal")
alt = [r for r in all_rows if r["base"] == ALT]
ref_ct = sum(1 for r in all_rows if r["base"] == REF)
out = {
    "alt_reads": alt,
    "n_alt": len(alt),
    "n_ref": ref_ct,
    "n_total": len(all_rows),
}
# context: bases around locus for context-error check requires reference; skip (read-only evidence)
print(json.dumps(out, indent=1))