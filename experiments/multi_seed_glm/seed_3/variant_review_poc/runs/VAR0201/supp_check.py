"""Supplementary per-read check for VAR0201 (my own scratch, not the shared script)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 150163311, "C", "T"

def summarize(h, sample):
    alt_rows, ref_rows = [], []
    for r in h.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        if seq is None:
            continue
        # find the variant base position within this read
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS - 1:
                if qpos is None:
                    break
                base, bq = seq[qpos], qual[qpos]
                md = "NM?" + str(r.get_tag("NM")) if r.has_tag("NM") else "-"
                end_dist = min(qpos, len(seq) - 1 - qpos)
                row = (base, bq, r.mapping_quality, end_dist, r.is_reverse, rpos - r.reference_start)
                (alt_rows if base == ALT else ref_rows if base == REF else []).append(row)
                break
    def stats(rows, label):
        rev = sum(1 for x in rows if x[4])
        print(f"{sample} {label}: n={len(rows)} rev={rev} fwd={len(rows)-rev}")
        for mqv in (0, 9, 19, 29):
            print(f"   MQ<{mqv+1}: {sum(1 for x in rows if x[2] <= mqv)}")
        ed = sorted(x[3] for x in rows)
        print(f"   end_dist min/med/max = {ed[0] if ed else '-'}/{ed[len(ed)//2] if ed else '-'}/{ed[-1] if ed else '-'}")
        print(f"   end_dist<=5: {sum(1 for x in rows if x[3] <= 5)}  <=15: {sum(1 for x in rows if x[3] <= 15)}  <=30: {sum(1 for x in rows if x[3] <= 30)}")
        bq = [x[1] for x in rows]
        print(f"   BQ med/min = {sorted(bq)[len(bq)//2] if bq else '-'}/{min(bq) if bq else '-'}")
        print(f"   delta(ref_pos - read_start) med = {sorted(x[5] for x in rows)[len(rows)//2] if rows else '-'}")
    stats(alt_rows, "ALT")
    stats([r for r in ref_rows], "REF")
    # strand split of ref reads near-end vs far
    rev_ref = [x for x in ref_rows if x[4]]
    print(f"{sample} REF-rev end_dist med = {sorted(x[3] for x in rev_ref)[len(rev_ref)//2] if rev_ref else '-'}")
    print()

for opener, name in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    with opener() as h:
        summarize(h, name)