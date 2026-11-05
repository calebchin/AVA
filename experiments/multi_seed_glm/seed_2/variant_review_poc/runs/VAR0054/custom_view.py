import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS1, REF, ALT = "chr10", 81559153, "C", "T"
POS0 = POS1 - 1

def collect(name):
    bam = (open_tumor if name=="tumor" else open_normal)()
    reads = []
    for r in bam.fetch(CHROM, POS0, POS0+1):
        if r.is_unmapped or r.mapping_quality < 1 or not r.get_forward_qualities():
            continue
        seq = r.query_sequence
        if seq is None: continue
        # base at position using pileup engine
        pos_base, bq = None, None
        for p in r.get_aligned_pairs(with_seq=False):
            if p[1] == POS0:
                q = p[0]
                if q is not None:
                    pos_base = seq[q]
                    bq = r.query_qualities[q]
                break
        if pos_base is None: continue
        reads.append(dict(name=name, read_id=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
                          start=r.reference_start, mapq=r.mapping_quality, base=pos_base, bq=bq,
                          nm=r.get_tag("NM") if r.has_tag("NM") else None,
                          mate_start=r.next_reference_start, tlen=r.template_length,
                          clip=r.query_alignment_start + (len(seq)-r.query_alignment_end)))
    bam.close()
    return reads

for sample in ("tumor", "normal"):
    reads = collect(sample)
    ref = [r for r in reads if r["base"] in ("C",) ]
    alts = [r for r in reads if r["base"] in ("T",)]
    others = [r for r in reads if r["base"] not in ("C","T")]
    print(f"=== {sample}: n={len(reads)} ref={len(ref)} alt={len(alts)} other={len(others)}")
    if ref:
        nms = [r["nm"] for r in ref if r["nm"] is not None]
        print("  ref NM dist:", {v:nms.count(v) for v in sorted(set(nms))}, "median", st.median(nms) if nms else None)
    for r in sorted(alts, key=lambda x: x["start"]):
        print("  ALT read:", {k:r[k] for k in ("read_id","strand","start","mapq","bq","nm","clip","tlen","mate_start")})
