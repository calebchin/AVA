import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS0 = "chr21", 13115661 - 1

def check(bam, label):
    mq_strand = collections.Counter(); ref_nm = []; ref_lowmq_fwd = 0; ref_lowmq_rev = 0
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            mq = int(aln.mapping_quality); rev = bool(aln.is_reverse)
            mq_strand[(base, mq_band(mq), rev)] += 1
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            if base == "T":
                ref_nm.append(nm)
                if mq < 30:
                    if rev: ref_lowmq_rev += 1
                    else: ref_lowmq_fwd += 1
    print(label, "band(strand) counts:", dict(mq_strand))
    print(label, "ref NM dist:", dict(collections.Counter(ref_nm)))
    print(label, "ref MQ<30 fwd/rev:", ref_lowmq_fwd, "/", ref_lowmq_rev)

def mq_band(m):
    if m < 10: return "0-9"
    if m < 20: return "10-19"
    if m < 30: return "20-29"
    return "30+"

b = bam_access.open_tumor(); check(b, "TUMOR"); b.close()
b = bam_access.open_normal(); check(b, "NORMAL"); b.close()
