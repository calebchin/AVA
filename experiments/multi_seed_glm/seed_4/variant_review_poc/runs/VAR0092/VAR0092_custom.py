"""Custom follow-up view for VAR0092 chr11:108864493 G>T.
Added over extract_pileup_features.py:
  - BQ histogram across ALL reads at the site (tumor+normal) to see if BQ=11 reads
    are a small outlier set or a broad low-BQ tail
  - cycle position of the variant base within each supporting read
  - alignment start (read-relative) vs cycle to detect end-of-read degradation
  - local sequence context +/-10bp and neighboring non-reference counts in a window
  - ref-read mismatch (NM) distribution for comparison with alt reads
"""
import sys, os, collections, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 108864493, "G", "T"
P0 = POS - 1  # 0-based

def summarize(sam, label):
    bq_all = collections.Counter()
    ref_nms, alt_reads = [], []
    depth = 0
    ctx = []
    for r in sam.fetch(CHROM, P0, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        depth += 1
        cols = r.get_aligned_pairs(matches_only=True)
        bq_at = None
        for cpos, rpos in cols:
            if rpos == P0:
                bq_at = r.query_qualities[cpos]
                seqbase = r.query_sequence[cpos]
        if bq_at is None:
            continue
        bq_all[bq_at] += 1
        if seqbase == ALT:
            # cycle within the FULL raw read (incl. soft clips) and within aligned part
            raw_idx = None
            off = 0
            for qpos, rpos in r.get_aligned_pairs():
                if qpos == cpos_val if False else False:
                    pass
            # simpler: find index in query via aligned_pairs full=True
            for qpos, rpos2 in r.get_aligned_pairs():
                if rpos2 == P0 and qpos is not None:
                    raw_idx = qpos
                    break
            aln_len = r.query_alignment_end - r.query_alignment_start
            cyc_from_5p_end_aln = cpos_val if False else None
            alt_reads.append({
                "name": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "bq": bq_at,
                "mapq": r.mapping_quality,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "raw_read_idx": raw_idx,
                "raw_read_len": r.infer_read_length(),
                "aligned_read_pos": cpos,
                "aligned_len": len(r.query_sequence),
                "start_off": r.query_alignment_start,
                "mate_start": r.next_reference_start,
                "fragment_start": r.reference_start,
            })
        elif seqbase != REF:
            ctx.append(seqbase)
        if seqbase == REF:
            try:
                ref_nms.append(r.get_tag("NM"))
            except KeyError:
                pass
    print(f"== {label} ==")
    print("depth:", depth)
    print("BQ histogram (all reads at site):", sorted(bq_all.items()))
    low = sum(v for k, v in bq_all.items() if k < 20)
    print("reads with BQ<20 at site:", low, "/", sum(bq_all.values()))
    print("ref-read NM distribution:", collections.Counter(ref_nms))
    print("alt reads:")
    for a in alt_reads:
        print("  ", json.dumps(a))
    qlist = [r.query_qualities[c] for r, c in []]
    return alt_reads

for sam, lab in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    summarize(sam, lab)
    sam.close()