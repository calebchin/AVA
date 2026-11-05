"""Dump per-read mismatch positions for ALT reads at chr19:21636437."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr19", 21636437
POS0 = POS - 1
REF, ALT = "G", "A"

def mismatches(r):
    ref = r.get_reference_sequence()
    out = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        qbase = r.query_sequence[qpos]
        if rpos is not None and qbase.upper() != ref[rpos - r.reference_start].upper():
            out.append((rpos + 1, ref[rpos - r.reference_start].upper(), qbase.upper(),
                        r.query_qualities[qpos]))
    return out

def scan(bam, label):
    rows = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        refpos, roff, off = r.reference_start, 0, None
        for op, l in r.cigartuples or []:
            if op in (0, 7, 8):
                if refpos <= POS0 < refpos + l:
                    off = roff + (POS0 - refpos)
                refpos += l; roff += l
            elif op in (2, 3):
                refpos += l
            elif op == 1:
                roff += l
        if off is None or off >= len(seq):
            continue
        if seq[off] == ALT:
            mm = mismatches(r)
            rows.append({
                "name": r.query_name,
                "start": r.reference_start, "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality, "softclip": ((r.cigartuples[0][1] if r.cigartuples[0][0]==4 else 0) +
                                                        (r.cigartuples[-1][1] if r.cigartuples[-1][0]==4 else 0)),
                "mismatches_pos_ref_alt_bq": mm,
            })
    return rows

res = {"tumor_alt": scan(open_tumor(), "tumor"), "normal_alt": scan(open_normal(), "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0097/alt_mismatch_detail.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))