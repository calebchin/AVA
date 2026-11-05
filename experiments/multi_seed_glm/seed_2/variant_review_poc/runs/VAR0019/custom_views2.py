import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 23941274
OFF = -12  # secondary mismatch offset seen on 3 alt reads

bt = bam_access.open_tumor()
bam = bt
win_reads = list(bam.fetch("chr22", POS0-60, POS0+61))

# base at specific positions from each read, split by allele & mq
def base_at(a, p):
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == p:
            return a.query_sequence[qs].upper(), a.query_qualities[qs]
    return None, None

site_p = POS0
pos2 = POS0 - 12
print("Tumor alt reads: base@site, base@-12, qual@-12")
alt_reads = [a for a in win_reads if POS0 in {rp for _, rp in a.get_aligned_pairs(matches_only=True)} and False]
alt_reads = [a for a in win_reads if base_at(a, POS0)[0] == "T"]
for a in alt_reads:
    b_site, q_site = base_at(a, site_p)
    if b_site not in ("T",): continue
    b2, q2 = base_at(a, pos2)
    print(f"  mq={a.mapping_quality} strand={'-' if a.is_reverse else '+'} start={a.reference_start} len={len(a.query_sequence)} site={b_site}/{q_site} pos-12={b2}/{q2}")

print("\nTumor ref+other reads: base@-12 counts (by mq>=20)")
c = collections.Counter()
for a in win_reads:
    b_site, _ = base_at(a, site_p)
    if b_site == "T": continue
    b2, q2 = base_at(a, pos2)
    if b2: c[(b2, a.mapping_quality >= 20)] += 1
print(" ", dict(c))

# what is the consensus (majority) base around pos2, and overall local seq
print("\nLocal context: column majority base MQ>=20, +/-15 pos")
for p in range(POS0-15, POS0+16):
    cnt = collections.Counter()
    for a in win_reads:
        bb, qq = base_at(a, p)
        if bb and a.mapping_quality >= 20:
            cnt[bb] += 1
    tot = sum(cnt.values())
    majb, mjc = cnt.most_common(1)[0]
    flag = " <<< alt-read-only minority?" if mjc < tot*0.9 else ""
    print(f"  {p-POS0:+d} {majb} {mjc}/{tot}{flag}")

# check normal at -12
print("\nNormal reads base@-12 counts")
bn2 = bam_access.open_normal()
cn = collections.Counter()
for a in bn2.fetch("chr22", pos2, pos2+1):
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == pos2:
            cn[a.query_sequence[qs].upper()] += 1
print(" ", dict(cn))

# alt read mate info & insert size
print("\nTumor alt read mate/insert info")
for a in alt_reads:
    print(f"  mq={a.mapping_quality} tid={a.reference_id} mate_tid={(a.next_reference_id) if a.mate_is_mapped() else 'unmapped'} "
          f"ins={abs(a.template_length)} proper={a.is_proper_pair} nm={a.get_tag('NM') if a.has_tag('NM') else None}")
