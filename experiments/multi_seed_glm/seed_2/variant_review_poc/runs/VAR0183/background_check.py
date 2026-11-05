import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS0 = "chr12", 19043924
bt = bam_access.open_tumor()
rows = []
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
        qp = pr.query_position
        if qp is None or a.query_sequence is None: continue
        qs = a.query_qualities
        rows.append(dict(base=a.query_sequence[qp].upper(),
                         bq=int(qs[qp]) if qs is not None else None,
                         qpos=qp, qlen=a.query_length,
                         read_mean_bq=round(float(st.mean(qs)),1) if qs is not None else None))
bt.close()
alt = [r for r in rows if r["base"]=="C"]
ref = [r for r in rows if r["base"]=="T"]
print("alt-read qlens:", sorted(r["qlen"] for r in alt))
print("ref-read qlens n=%d min/med/max:" % len(ref), min(r["qlen"] for r in ref), st.median(r["qlen"] for r in ref), max(r["qlen"] for r in ref))
print("ref-read qlen histogram:", {q: sum(1 for r in ref if r["qlen"]==q) for q in sorted({r["qlen"] for r in ref})})
print("ref-reads with qpos<4:", sum(1 for r in ref if r["qpos"]<4), "/", len(ref))
print("ref-reads with qpos<4 and site-BQ<40:", sum(1 for r in ref if r["qpos"]<4 and r["bq"]<40))
print("qpos<4 read details (base, bq, readmean, qpos, qlen):")
for r in rows:
    if r["qpos"]<4:
        print("  ", r["base"], r["bq"], r["read_mean_bq"], r["qpos"], r["qlen"])
