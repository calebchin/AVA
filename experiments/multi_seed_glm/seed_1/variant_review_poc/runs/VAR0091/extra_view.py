import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

POS = 130085082  # 1-based
CHROM = "chr12"

def survey(handle, label):
    cols = collections.defaultdict(collections.Counter)
    for p in handle.pileup(CHROM, POS-1, POS, truncate=False, stepper="nofilter"):
        if p.reference_pos < POS-31 or p.reference_pos > POS+9:
            continue
        for r in p.pileups:
            if r.is_refskip or r.is_del:
                continue
            q = r.alignment.query_sequence[r.query_position]
            if r.query_position is not None:
                bq = r.alignment.query_qualities[r.query_position]
            else:
                bq = 0
            cols[p.reference_pos][q] += 1
    print(label)
    for pos in sorted(cols):
        off = pos - (POS-1)
        if -3 <= off <= 3:
            print("  offset %+d%s: %s" % (off, "*" if off==0 else " ", dict(cols[pos])))

survey(open_tumor(), "TUMOR -7..+3 context:")
survey(open_normal(), "NORMAL -7..+3 context:")

# alt-read mismatch specificity: where do mismatches fall in alt vs ref reads?
def mism(handle, label):
    alt_m, ref_m = [], []
    for r in handle.fetch(CHROM, POS-201, POS+200):
        if r.mapping_quality < 1 or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if not seq:
            continue
        qpos = r.get_reference_positions(full_length=True)
        idx = None
        for i, rp in enumerate(qpos):
            if rp == POS-1:
                idx = i
                break
        if idx is None or idx >= len(seq):
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        (alt_m if seq[idx].upper() == "C" else ref_m).append(nm)
    print(label, "alt-read NM list:", alt_m, "| ref-read NM list:", ref_m)

mism(open_tumor(), "TUMOR")
