import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 23941274
bt = bam_access.open_tumor()
def base_at(a, p):
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == p: return a.query_sequence[qs].upper(), a.query_qualities[qs]
    return None, None
alt_reads = []
for a in bt.fetch("chr22", POS0, POS0+1):
    b,_ = base_at(a, POS0)
    if b == "T": alt_reads.append(a)
print("TUMOR ALT READS detail:")
for a in alt_reads:
    tags = {t: a.get_tag(t) for t in ("SA","XA") if a.has_tag(t)}
    print(f"  mq={a.mapping_quality} start={a.reference_start} len={len(a.query_sequence)} cigar={a.cigarstring} "
          f"mate_mapped={bool(a.mate_is_mapped)} mate_tid={a.next_reference_id if a.mate_is_mapped else None} "
          f"mate_pos={a.next_reference_start} ins={abs(a.template_length)} tags={tags} nm={a.get_tag('NM') if a.has_tag('NM') else None} "
          f"strand={'-' if a.is_reverse else '+'} dup={a.is_duplicate}")

# check whether tumor ref reads near site also include any MQ0 (from bigger window) and depth profile
mq0_window = 0
for a in bt.fetch("chr22", POS0-100, POS0+100):
    if a.mapping_quality == 0: mq0_window += 1
print(f"window +/-100: MQ0 reads = {mq0_window}")

# normal: check the same site base qualities and any near-variant noise
bn = bam_access.open_normal()
c = collections.Counter()
for a in bn.fetch("chr22", POS0, POS0+1):
    b,_ = base_at(a, POS0)
    c[b] += 1
print("NORMAL site bases:", dict(c))

# tumor: strand of alt reads by read length; look for low-BQ cluster
print("TUMOR alt per-read: end_dist computed")
for a in alt_reads:
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qlen = len(a.query_sequence)
            print(f"  start={a.reference_start} qpos={qs} readlen={qlen} end_dist_left={qs} end_dist_right={qlen-1-qs}")
