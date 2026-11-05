import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM = "chr17"
POS1 = 73387878          # 1-based target
CAND0 = None             # discovered from column reference_pos

def inspect(name, opener, target0):
    bam = opener()
    counts = {}
    for p in bam.pileup(CHROM, target0, target0+1, truncate=True, stepper="nofilter", min_baseq=0, min_mq=0):
        col = p
        if col.reference_pos != target0: continue
        altreads = []
        for r in col.pileups:
            if r.is_del or r.is_refskip: continue
            seq = r.alignment.query_sequence
            if not seq: continue
            b = seq[r.query_position]
            counts[b] = counts.get(b, 0) + 1
            read = r.alignment
            nm = read.get_tag("NM") if read.has_tag("NM") else None
            if b == "T":
                altreads.append(f"  {name} {read.query_name} start={read.reference_start+1} strand={'+' if not read.is_reverse else '-'} MAPQ={read.mapping_quality} mateStart={read.next_reference_start+1 if read.next_reference_start>=0 else None} qlen={read.query_length} CIGAR={read.cigarstring} NM={nm}")
        for line in altreads: print(line)
    print(name, f"observed bases at 1-based {target0+1} ->", dict(sorted(counts.items())))
    bam.close()

# 0-based index of the 1-based position
TARGET0 = 73387878 - 1 + 0  # 1-based pos -> 0-based is pos-1
# but confirm: check both candidate offsets' ref context to disambiguate
for cand in (73387877, 73387878):
    nm = "NORMAL-official"
    bam = open_normal()
    for p in bam.pileup(CHROM, cand, cand+1, truncate=True, stepper="nofilter", min_baseq=0, min_mq=0):
        if p.reference_pos == cand:
            cs = []
            for r in p.pileups:
                if r.is_del or r.is_refskip or not r.alignment.query_sequence: continue
                cs.append("".join(r.alignment.query_sequence[max(0,r.query_position-1): r.query_position+2]))
            print("offset", cand, "->1based", cand+1, "center base counts:", dict(Counter(c[1] for c in cs if len(c)==3)), "triples sample:", cs[:5])
    bam.close()
print("===== alt reads at 1-based 73387878 (0-based 73387877) =====")
inspect("NORMAL", open_normal, 73387877)
inspect("TUMOR", open_tumor, 73387877)
