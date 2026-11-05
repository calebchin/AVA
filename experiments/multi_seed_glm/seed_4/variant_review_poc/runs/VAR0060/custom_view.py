import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr15", 37614558, "T", "A"
pos0 = POS - 1

for name, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        rows = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            rows.append((base, bq, aln.mapping_quality, aln.is_reverse, nm, end_dist, int(aln.reference_start)))
        ref_rows = [r for r in rows if r[0] == REF]
        alt_rows = [r for r in rows if r[0] == ALT]
        print(f"== {name}: depth={len(rows)} ref={len(ref_rows)} alt={len(alt_rows)}")
        ref_nms = [r[4] for r in ref_rows if r[4] is not None]
        print(f"   ref NM: median={st.median(ref_nms)} mean={st.mean(ref_nms):.2f} "
              f"min={min(ref_nms)} max={max(ref_nms)} hist={ {v: ref_nms.count(v) for v in sorted(set(ref_nms))} }")
        alt_nms = [r[4] for r in alt_rows if r[4] is not None]
        if alt_nms:
            print(f"   alt NM: {sorted(alt_nms)}")
        print("   alt rows (base,bq,mq,rev,nm,enddist,start):")
        for r in alt_rows:
            print("     ", r)
        # position of alt base within the query reads: also show how many ref reads at NM>=3
        print(f"   ref NM>=3 count: {sum(1 for n in ref_nms if n >= 3)} / {len(ref_nms)}")
        # ref reads with bq<30 count
        print(f"   ref bq<30 count: {sum(1 for r in ref_rows if r[1] is not None and r[1] < 30)}")