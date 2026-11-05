import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos0 = "chr9", 85626697

bam = open_tumor()
# grab reference sequence via header reference
import pysam
try:
    h = bam.header
    for rec in h.to_dict().get('SQ', []):
        if rec['SN'] == chrom:
            print("SQ tags:", sorted(rec.keys()))
    try:
        seq = bam.fetch_reference(chrom, pos0-160, pos0+160)
        print("got refseq len", len(seq))
    except Exception as e:
        seq = None
        print("fetch_reference failed:", e)
except Exception as e:
    seq = None; print("hdr err", e)

alt_reads, ref_reads = [], []
for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
    if pr.reference_pos != pos0: continue
    for pu in pr.pileups:
        a = pu.alignment
        if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
        (alt_reads if pu.alignment.query_sequence[pu.query_position]=="C" else ref_reads).append(a)

def mismat(a, seq):
    out = []
    for p,q in a.get_aligned_pairs(matches_only=True):
        rbase = seq[p] if seq is not None else None
        if rbase is None or rbase.upper()!=q.upper():
            out.append((p, q.upper() if rbase else '?', rbase.upper() if rbase else '?'))
    return out

print("refseq" if seq else "no seq")
cnt = collections.Counter()
for a in alt_reads[:60]:
    m = mismat(a, seq)
    cnt[a.get_tag("NM") if a.has_tag("NM") else None] += 1
    if m: print(a.query_name[:18], "L", a.infer_read_length(), "NM", a.get_tag("NM"), "->", m)
print("alt read count:", len(alt_reads), "NM dist:", dict(cnt))
