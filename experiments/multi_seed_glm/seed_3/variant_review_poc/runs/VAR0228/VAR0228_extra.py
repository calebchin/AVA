import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS = 17037973  # 1-based
REF = "T"

def pileup_window(bam, label):
    counts = {}
    per_read = []
    for p in bam.pileup("chr22", POS-8, POS+8, truncate=False, stepper="samtools",
                        min_baseq=0, min_mq=0, fasta=None):
            if p.reference_pos + 1 == POS:
                for pr in p.pileups:
                    if pr.is_del or pr.is_refskip:
                        per_read.append((pr.alignment.query_name, "del/skip"))
                        continue
                    b = pr.alignment.query_sequence[pr.query_position]
                    per_read.append((pr.alignment.query_name, b, pr.alignment.mapping_quality,
                                     pr.alignment.is_reverse, pr.alignment.query_qualities[pr.query_position]))
    return per_read

bt, bn = bam_access.open_tumor(), bam_access.open_normal()
rows = pileup_window(bt, "tumor")
print("TUMOR read-by-ref-read at locus: n=%d" % len(rows))
for r in rows:
    if len(r) >= 3 and r[1] != REF and r[1] not in ("del/skip",):
        print(r)
    elif len(r)==2:
        print(r)

# read-level detail on tumor alt reads
print("---- tumor non-ref reads full detail ----")
for r in bt.fetch("chr22", POS-1, POS):
    qp = None
    for read_pos, ref_pos in r.get_aligned_pairs():
        if ref_pos == POS-1:
            qp = read_pos
            break
    if qp is None: continue
    b = r.query_sequence[qp]
    if b != REF:
        print(dict(name=r.query_name, base=b, bq=int(r.query_qualities[qp]),
                   mapq=r.mapping_quality, rev=r.is_reverse, nm=r.get_tag("NM"),
                   start=r.reference_start, end=r.reference_end, cig=r.cigarstring,
                   sc_left=r.cigartuples[0][0]==4, sc_right=r.cigartuples[-1][0]==4,
                   mateRev=r.mate_is_reverse, propPair=r.is_proper_pair,
                   dup=r.is_duplicate, insQual=int(r.query_qualities[qp]) if False else None))

print("---- normal non-ref reads full detail ----")
for r in bn.fetch("chr22", POS-1, POS):
    qp = None
    for read_pos, ref_pos in r.get_aligned_pairs():
        if ref_pos == POS-1:
            qp = read_pos
            break
    if qp is None: continue
    b = r.query_sequence[qp]
    if b != REF:
        print(dict(name=r.query_name, base=b, bq=int(r.query_qualities[qp]),
                   mapq=r.mapping_quality, rev=r.is_reverse, nm=r.get_tag("NM"),
                   start=r.reference_start, end=r.reference_end, cig=r.cigarstring,
                   propPair=r.is_proper_pair))
