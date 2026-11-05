import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

POS = 131853141
CHROM = "chr10"
out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS-1, POS)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    detail = []
    alt_mismatch_positions = []
    for r in reads:
        pairs = [(rp, qp) for rp, qp in r.get_aligned_pairs() if qp is not None and rp is not None]
        pmap = dict(pairs)
        qpos = pmap.get(POS-1)
        if qpos is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        base = seq[qpos].upper()
        edist = min(qpos - r.query_alignment_start, r.query_alignment_end - 1 - qpos)
        # relative mismatch positions vs the variant position (in query offsets)
        rel_mis = []
        for rp, qp in pairs:
            if rp is None or qp is None: continue
            # reference base unknown without a fasta; instead report query positions differing
            pass
        detail.append({
            "start": r.reference_start, "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": qual[qpos], "mapq": r.mapping_quality,
            "end_dist": edist, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "rlen": r.query_alignment_length,
            "mate_start": r.next_reference_start,
        })
    alts = [d for d in detail if d["base"] == "T"]
    refs = [d for d in detail if d["base"] == "G"]
    others = [d for d in detail if d["base"] not in ("G", "T")]
    nm_all = [d["nm"] for d in detail if d["nm"] is not None]
    alt_mate_starts = set(d["mate_start"] for d in alts)
    alt_names = []
    for d in alts:
        pass
    out[name] = {
        "n_detail": len(detail),
        "alt_reads": alts,
        "alt_mate_starts": sorted(alt_mate_starts),
        "ref_nm_counts": {str(v): sum(1 for e in refs if e["nm"] == v) for v in sorted(set(e["nm"] for e in refs if e["nm"] is not None))},
        "ref_end_dist_min": min(e["end_dist"] for e in refs) if refs else None,
        "other_reads": others,
    }
    bam.close()

print(json.dumps(out, indent=1, default=str))
