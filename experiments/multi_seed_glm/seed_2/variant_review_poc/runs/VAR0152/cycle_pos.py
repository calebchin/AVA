import sys, time, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 17903638 - 1
def run(tag):
    for attempt in (1,2,3):
        try:
            bam = bam_access.open_tumor() if tag=="tumor" else bam_access.open_normal()
            break
        except Exception:
            if attempt==3: raise
            time.sleep(5)
    alt_q, ref_q, other_q = [], [], []
    for col in bam.pileup("chr17", POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail: continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            cyc = qpos if not aln.is_reverse else qlen - 1 - qpos  # flowcell cycle approx (first-synthesis)
            row = (bq, aln.mapping_quality, qpos, qlen, round(qpos/qlen,2))
            (alt_q if base=="G" else ref_q if base=="T" else other_q).append(row)
    bam.close()
    for name, arr in (("ALT", alt_q), ("REF_fwd", [r for r in ref_q]), ("OTHER", other_q)):
        if not arr: continue
        print(f"{tag} {name}: n={len(arr)} qpos={[r[0+2] for r in arr]} frac_read={[r[4] for r in arr]} bq={sorted(r[0] for r in arr if r[0] is not None)}")
run("tumor"); run("normal")
