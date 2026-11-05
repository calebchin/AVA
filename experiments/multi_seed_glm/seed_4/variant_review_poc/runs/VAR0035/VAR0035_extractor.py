import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr9", 88422638   # 1-based
RPOS = POS - 1
REF, ALT = "C", "A"
F = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = []
    for r in bam.fetch(CHROM, RPOS, RPOS + 1):
        if r.is_unmapped:
            continue
        reads.append(r)
    rec = []
    for r in reads:
        seq = r.query_sequence if r.query_sequence is not None else ""
        quals = r.query_qualities
        # alignment position of the queried locus
        apos = r.get_reference_positions()
        idx = None
        for i, p in enumerate(apos):
            if p == RPOS:
                idx = i
                break
        entry = {
            "qname": r.query_name,
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "ref_start": r.reference_start + 1,
            "ref_end": r.reference_end,
            "mapq": r.mapping_quality,
            "query_len": r.query_length,
            "ref_len_span": r.reference_length,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "dup": r.is_duplicate,
            "secondary": r.is_secondary,
            "supp": r.is_supplementary,
            "proper": r.is_proper_pair,
            "mate_pos": (r.next_reference_start + 1) if r.next_reference_id >= 0 else None,
            "mate_rev": r.mate_is_reverse,
            "first_in_pair": r.is_read1,
            "has_locus": idx is not None,
        }
        if idx is not None:
            entry["end_dist_5p"] = idx
            entry["end_dist_3p"] = (len(apos) - 1 - idx)
            entry["loc_bq"] = quals[idx] if quals is not None else None
            entry["loc_base"] = seq[idx] if seq else None
            # mismatch positions: list of (ref_pos_1based, base, bq) where read base != ref
            mism = []
            for i, p in enumerate(apos):
                if i < len(seq) and seq[i] not in ("N",):
                    b = seq[i]
                    if b.upper() != REF:
                        mism.append({"ref": p + 1, "base": b, "bq": quals[i] if quals is not None else None})
            entry["mismatches_vs_ref"] = mism
            # quality context around locus: 5bp window
            ctx = {}
            for j in range(max(0, idx - 5), min(len(apos), idx + 6)):
                ctx[apos[j] + 1] = {"base": seq[j], "bq": quals[j] if quals is not None else None}
            entry["context_5bp"] = ctx
        rec.append(entry)
    # also count pileup base distribution from primary aligned reads including locus
    f, rr, other, noloc = 0, 0, [], 0
    for e in rec:
        if not e["has_locus"]:
            noloc += 1
            continue
        if e["loc_base"] is None:
            noloc += 1
        elif e["loc_base"] == REF:
            f += 1
        elif e["loc_base"] == ALT:
            rr += 1
        else:
            other.append((e["qname"], e["loc_base"]))
    F[name] = {
        "reads_overlapping_region": len(rec),
        "reads_with_locus": len(rec) - noloc,
        "ref_reads": f,
        "alt_reads": rr,
        "other_bases": other,
        "read_table": rec,
    }
    bam.close()

print(json.dumps(F, indent=1))