import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr3", 67167174
POS0 = POS - 1
bam = bam_access.open_tumor()
rows = []
mismatch_pos_summary = []
for al in bam.fetch(CHROM, POS0, POS + 1):
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pairs = [(p[1], p[0]) for p in al.get_aligned_pairs(matches_only=True)]
    qpos = dict((r, q) for r, q in pairs).get(POS0)
    if qpos is None:
        continue
    raw = al.query_sequence[qpos].upper()
    qlen = al.query_length
    if raw != "C":
        md = al.get_tag("MD") if al.has_tag("MD") else None
        rec = dict(read=al.query_name, strand="-" if al.is_reverse else "+", base=raw,
                   bq=int(al.query_qualities[qpos]), nm=int(al.get_tag("NM")) if al.has_tag("NM") else None,
                   md=md, start=al.reference_start, qlen=qlen, cigar=al.cigarstring,
                   pos_from_start=qpos, pos_from_end=qlen - 1 - qpos)
        # locate mismatch positions from MD string (positions are 1-based ref offsets from read start)
        mm_offsets = []
        if md:
            import re
            ref_off = 0
            tokens = re.findall(r"(\d+)|([ACGTN]|\^[A-Z]+)", md)
            # walk MD: number = ref bases matching; letters = single mismatch at that ref offset
            idx = 0
            cur = 0
            for num, mis in re.findall(r"(\d+)|(\^?[A-Z]+)", md):
                if num:
                    cur += int(num)
                else:
                    mm_offsets.append(cur)
                    cur += len(mis.lstrip("^")) if mis.startswith("^") else 1
                    # deletions consume ref bases but no query
        rec["mm_ref_offsets_from_read_start_0based"] = mm_offsets
        dists = [abs(o - qpos) for o in mm_offsets]
        rec["mm_min_dist_from_variant"] = min(dists) if dists else None
        rows.append(rec)
bam.close()
print(json.dumps(rows, indent=2))