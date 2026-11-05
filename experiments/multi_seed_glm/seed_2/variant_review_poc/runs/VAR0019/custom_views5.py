import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 23941274
bt = bam_access.open_tumor()

def base_at(a, p):
    for qs, rp in a.get_aligned_pairs(matches_only=True):
        if rp == p: return a.query_sequence[qs].upper()
    return None

ref_reads, alt_reads = [], []
for a in bt.fetch("chr22", POS0, POS0+1):
    b = base_at(a, POS0)
    if b == "T": alt_reads.append(a)
    elif b == "G": ref_reads.append(a)

print("REF reads XA detail (pos, cigar length, NM at alternate):")
cnm = collections.Counter(); cpos = []
for a in ref_reads:
    if a.has_tag("XA"):
        for x in a.get_tag("XA").split(";"):
            if not x: continue
            parts = x.split(",")
            cpos.append(int(parts[1])); cnm[int(parts[3])] += 1
print("  site-ref XA positions range:", min(cpos) if cpos else "n/a", max(cpos) if cpos else "n/a")
print("  site-ref XA NM distribution:", dict(sorted(cnm.items())))
print("  ref mapq with XA:", collections.Counter(a.mapping_quality//10*10 for a in ref_reads if a.has_tag("XA")))
print("  ref mapq without XA:", collections.Counter(a.mapping_quality//10*10 for a in ref_reads if not a.has_tag("XA")))

print("ALT reads XA NM distribution:", collections.Counter(int(x.split(',')[3]) for a in alt_reads if a.has_tag('XA') for x in a.get_tag('XA').split(';') if x))
print("ALT reads XA positions:", [int(x.split(',')[1]) for a in alt_reads if a.has_tag('XA') for x in a.get_tag('XA').split(';') if x])

# Also normal reads XA
bn = bam_access.open_normal()
cnm_n = collections.Counter()
for a in bn.fetch("chr22", POS0, POS0+1):
    if a.has_tag("XA"):
        for x in a.get_tag("XA").split(";"):
            if x: cnm_n[int(x.split(',')[3])] += 1
print("NORMAL site-ref XA NM distribution:", dict(sorted(cnm_n.items())))
