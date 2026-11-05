import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0115")
import bam_access, pysam

CHROM, POS1, REF, ALT = "chr19", 55767455, "T", "A"
POS0 = POS1 - 1

for name, opener, tag in (("TUMOR", bam_access.open_tumor, "tumor"), ("NORMAL", bam_access.open_normal, "normal")):
    bam = opener()
    print(f"===== {tag} =====")
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        alt_reads, ref_reads = [], []
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            rec = dict(base=base, bq=bq, mq=aln.mapping_quality, nm=nm,
                       strand="+" if not aln.is_reverse else "-",
                       start=aln.reference_start, end=aln.reference_end,
                       qname=aln.query_name,
                       mate_ref=aln.next_reference_start, mate_rid=aln.next_reference_id,
                       cigar=aln.cigarstring,
                       sc=sum(l for op,l in (aln.cigartuples or []) if op==4))
            (alt_reads if base == ALT else ref_reads).append(rec)
        from collections import Counter
        print(f"depth={len(alt_reads)+len(ref_reads)} ref={len(ref_reads)} alt={len(alt_reads)} other={sum(1 for p in col.pileups if p.query_position is not None and p.alignment.query_sequence[p.query_position].upper() not in ('T','A'))}")
        print("ref MQ dist:", sorted(Counter(r['mq'] for r in ref_reads).items()))
        print("alt MQ dist:", sorted(Counter(r['mq'] for r in alt_reads).items()))
        print("ref NM dist:", sorted(Counter(r['nm'] for r in ref_reads).items()))
        print("alt NM dist:", sorted(Counter(r['nm'] for r in alt_reads).items()))
        print("-- alt reads detail --")
        for r in alt_reads:
            print(r)
        print("-- ref read detail sample (first 20) --")
        for r in ref_reads[:20]:
            print(r)
        for r in alt_reads:
            print(r)
