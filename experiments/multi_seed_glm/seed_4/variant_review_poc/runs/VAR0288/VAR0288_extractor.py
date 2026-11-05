import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr2", 7329171, "C", "T"  # 0-based pos

out = {"tumor_alt_reads": [], "tumor_fwd_CtoT_context": None, "tumor_base_counts_fwd_strand": {}, "tumor_base_counts_rev_strand": {}}

tf = open_tumor()
for col in tf.pileup(CHROM, POS, POS+1, stepper="samtools", min_baseq=0, min_mq=0, truncate=True):
    if col.reference_pos != POS: continue
    for pr in col.pileups:
        r = pr.alignment
        if r.is_unmapped or r.is_duplicate: continue
        strand = "+" if not r.is_reverse else "-"
        cq = col.get_qual(pr) if False else None
        b = (r.query_sequence or "")[pr.query_position] if pr.query_position is not None else "?"
        if pr.query_position is not None:
            q = (r.query_qualities[pr.query_position] if r.query_qualities is not None else -1)
        else:
            q = -1
        d = {"strand": strand, "mq": r.mapping_quality, "bq_at_site": q, "read_len": r.query_length,
             "dist_to_left_end": pr.query_position, "dist_to_right_end": r.query_length - 1 - pr.query_position,
             "nm": r.get_tag("NM") if r.has_tag("NM") else None,
             "mate_mq": r.mate_is_unmapped and -1 or None, "start": r.reference_start, "name": r.query_name}
        try:
            mq2 = tf.mate(r).mapping_quality if not r.mate_is_unmapped else -1
        except Exception:
            mq2 = -2
        d["mate_mq"] = mq2
        # leftmost reference pos of read
        d["read_start"] = r.reference_start + 1
        d["read_end"] = r.reference_end + 1
        cnt = out["tumor_base_counts_" + ("fwd_strand" if strand=="+" else "rev_strand")]
        cnt[b] = cnt.get(b, 0) + 1
        if b == ALT.upper() and strand == "+":
            # variant cycle position: fraction along read
            d["frac_along_read"] = pr.query_position / r.query_length
            out["tumor_alt_reads"].append(d)
tf.close()

# context: neighboring ref-matching windows not easily needed; save
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0288/extra_probe.json","w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
