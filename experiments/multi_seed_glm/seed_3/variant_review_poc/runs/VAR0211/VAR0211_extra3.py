# Extra view v3: which reads carry the minority T at 246, 253, 268, and where does
# each read fall relative to read ends / fragment starts; overlap between sites.
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 131680246
SITES = [131680246, 131680253, 131680268]

def reads_at(handle, pos, label):
    out = []
    for p in handle.pileup(CHROM, pos - 1, pos):
        if p.reference_pos != pos - 1:
            continue
        for r in p.pileups:
            al = r.alignment
            q = al.query_sequence; bq = al.query_qualities; qi = r.query_position
            if qi is None:
                continue
            out.append({
                "name": al.query_name, "flag_strand": al.is_reverse,
                "start": al.reference_start, "end": al.reference_end,
                "base": q[qi], "bq": int(bq[qi]) if bq is not None else -1,
                "mapq": int(al.mapping_quality), "dup": al.is_duplicate,
                "read_end_dist": min(qi, len(q) - 1 - qi),
                "nm": al.get_tag("NM") if al.has_tag("NM") else -1,
            })
    return out

tf = open_tumor(); nf = open_normal()
tot = {}
for pos in SITES:
    t = reads_at(tf, pos, "tumor")
    n = reads_at(nf, pos, "normal")
    tt = [x for x in t if x["base"] == "T"]
    nn = [x for x in n if x["base"] == "T"]
    print(f"--- pos {pos} ---")
    print(f"  TUMOR T reads: {len(tt)}")
    for x in tt:
        print(f"    {x}")
    print(f"  NORMAL T reads: {len(nn)}")
    for x in nn:
        print(f"    {x}")
    tot[pos] = (set(x["name"] for x in tt), set(x["name"] for x in nn))
i1, i2 = tot[131680246][0], tot[131680253][0]
print("overlap tumor names 246 vs 253:", i1 & i2)
i1n, i2n = tot[131680246][1], tot[131680253][1]
print("overlap normal names 246 vs 253:", i1n & i2n)
tf.close(); nf.close()