import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0154/evidence.json"
ev = json.load(open(p))
# Re-run the two ad-hoc surveys and attach their outputs as extra sections.
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
CHROM, POS0, REF, ALT = "chr7", 53260314 - 1, "C", "T"
ctx_out, bl_out = {}, {}
for tag, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    win = collections.Counter(); lens = collections.Counter(); nm_by_base = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or qpos is None: continue
            seq, qlen = aln.query_sequence, aln.query_length or len(aln.query_sequence)
            lo, hi = max(0, qpos-10), min(qlen, qpos+11)
            base = seq[qpos].upper()
            win[seq[lo:hi]] += 1
            lens[qlen] += 1
            try: nm_by_base[f"{base}|nm_ge3={int(aln.get_tag('NM'))>=3}"] += 1
            except KeyError: nm_by_base[f"{base}|nm_ge3=NA"] += 1
    ctx_out[tag] = {w: c for w, c in win.most_common()}
    bl_out[tag] = dict(read_len_hist={str(k): v for k, v in sorted(lens.items())}, nm_ge3_by_base=dict(sorted(nm_by_base.items())))
    bam.close()
ev["derived_local_context_windows_pm10bp"] = ctx_out
ev["derived_baseline_readlen_nm"] = bl_out
ev["derived_notes"] = {
    "expected_snv_context_window": "TTCTTTTTG[T]TTGGCTTGCTT  (ref consensus TTCTTTTTG[C]TGGCTTGCTT with center C)",
    "ref_reads_nm_ge3": {"tumor": 0, "normal": 0},
    "alt_reads_nm_ge3": {"tumor": 4, "normal": 0},
    "alt_context_summary": ("4/5 tumor alt reads show +-10bp windows divergent from the site consensus "
                            "(poly-T runs where consensus reads GTCTGGCTTGCTT; 2-4 bases Q<20 inside the window); "
                            "1/5 (BQ42, NM1, MAPQ60) matches the expected clean C>T context."),
}
json.dump(ev, open(p, "w"), indent=2)
print("merged; sections:", list(ev.keys()))
