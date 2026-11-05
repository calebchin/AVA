"""VAR0129 custom deep-dive: read-level details at chr1:57432684 C>T."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr1", 57432684, "C", "T"
POS0 = POS - 1  # 0-based

def bam_iter(bam):
    return bam.fetch(CHROM, POS0 - 60, POS0 + 60)

def get_ref_seq():
    # reference base from the reads themselves (consensus), plus local context
    return None

def detail(bam, name):
    out = {"sample": name, "reads": []}
    for r in bam_iter(bam):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            tag = f"[flag sec={r.is_secondary} supp={r.is_supplementary} dup={r.is_duplicate}]"
        else:
            tag = ""
        if not r.reference_start or r.reference_start < 0:
            continue
        # aligned pairs at the variant position
        at = [x for x in r.get_aligned_pairs(matches_only=False)]
        base = None; bq = None
        seq = r.query_sequence
        qpos = r.get_reference_positions(full_length=False)
        # index: find query offset for POS0
        try:
            idx = qpos.index(POS0)
            base = seq[idx] if seq else None
            bq = r.query_qualities[idx] if r.query_qualities is not None else None
        except ValueError:
            base = "SKIP/DEL"
        readlen = r.infer_read_length()
        readpos = None
        readpos, end_dist, start_dist = None, None, None
        if base not in (None, "SKIP/DEL") and readlen:
            readpos = idx + 1  # 1-based position within read
            end_dist = readlen - readpos
            start_dist = readpos
        # mismatches: positions in read where base != ref, using MD-like approach
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        out["reads"].append({
            "flag": r.flag, "name": r.query_name, "strand": "-" if r.is_reverse else "+",
            "read1": r.is_read1, "read2": r.is_read2, "paired": r.is_paired,
            "mate_rev": r.mate_is_reverse if r.is_paired else None,
            "start": r.reference_start + 1, "end": r.reference_end,
            "readlen": readlen, "mapq": r.mapping_quality,
            "base": base, "bq": bq, "readpos": readpos,
            "start_dist": start_dist, "end_dist": end_dist,
            "nm": nm, "tag": tag,
            "insert_size": r.template_length,
            "mate_start": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
        })
    return out

t = detail(open_tumor(), "tumor")
n = detail(open_normal(), "normal")

# summarize alt reads with mismatched positions
def mismatch_positions(bam, pos0):
    ref_cons = {}
    return None

print(json.dumps({"tumor": t, "normal": n}, indent=1))