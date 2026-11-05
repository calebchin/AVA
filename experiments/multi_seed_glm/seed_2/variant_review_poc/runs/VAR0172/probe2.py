import sys, pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS1, REF, ALT = "chr20", 54594713, "G", "A"
POS0 = POS1 - 1
bt = bam_access.open_tumor()
# window sanity check
for p in range(POS0-3, POS0+4):
    cols = list(bt.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False))
    n = sum(1 for c in cols if c.reference_pos == p)
    print("win pos", p+1, "cols:", len(cols), "matching:", n)
# MD tags + per-read mismatch positions for alt reads
print("---- alt read detail (tumor) ----")
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        a, qpos = pr.alignment, pr.query_position
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
        b = (a.query_sequence or "")[qpos].upper()
        if b != ALT: continue
        try: md = a.get_tag("MD")
        except KeyError: md = None
        print("name", a.query_name, "bq", int(a.query_qualities[qpos]), "nm", a.get_tag("NM"), "md", md,
              "cigar", a.cigarstring, "start", a.reference_start, "len", a.query_length,
              "seq", (a.query_sequence or "")[:60])
        # per-base qualities near qpos
        qs = a.query_qualities
        lo, hi = max(0, qpos-8), min(len(qs), qpos+9)
        print("   qual window @qpos-8..+8:", list(qs[lo:hi]))
        print("   seq window:", (a.query_sequence or "")[lo:hi])
bt.close()
print("---- normal alt read ----")
bn = bam_access.open_normal()
for col in bn.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        a, qpos = pr.alignment, pr.query_position
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
        b = (a.query_sequence or "")[qpos].upper()
        if b != ALT: continue
        try: md = a.get_tag("MD")
        except KeyError: md = None
        print("name", a.query_name, "bq", int(a.query_qualities[qpos]), "nm", a.get_tag("NM"), "md", md, "cigar", a.cigarstring)
bn.close()
