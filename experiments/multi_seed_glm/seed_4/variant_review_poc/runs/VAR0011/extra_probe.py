import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS, REF, ALT = "chr8", 136370294, "C", "T"
zero = POS - 1

tf = open_tumor()
alts = []
for r in tf.fetch(CHROM, zero, POS):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    seq = r.query_sequence
    quals = r.query_qualities
    pos0 = r.query_alignment_start
    # aligned position check
    ap = r.get_aligned_pairs(matches_only=False, with_seq=False) if False else None
    base = None
    bq = None
    for qpos, rpos in r.get_aligned_pairs():
        if rpos == zero and qpos is not None:
            base = seq[qpos]
            bq = quals[qpos]
            break
    if base == ALT:
        alts.append(r)

print("n_alt_reads:", len(alts))
frag = {}
for r in alts:
    key = (r.query_name, r.next_reference_start if r.next_reference_id >= 0 else None)
    d = (r.query_name,
         "dup" if r.is_duplicate else "-",
         "read1" if not r.is_read2 else "read2",
         r.reference_start, r.next_reference_start,
         "F" if not r.is_reverse else "R",
         "R1rev" if (r.is_reverse and not r.is_read2) else ("R2rev" if (r.is_reverse and r.is_read2) else ("R1fwd" if not r.is_read2 else "R2fwd")))
    print(d)
    frag.setdefault(r.query_name, 0)
    frag[r.query_name] += 1
print("distinct query_names:", len(frag))

import collections
starts = collections.Counter(r.reference_start for r in alts)
print("starts:", dict(starts))

# overlap check: for reads sharing a start, do they come from same fragment (two mates)?
by_name = collections.defaultdict(list)
for r in alts:
    by_name[r.query_name].append(r)
for name, rs in by_name.items():
    if len(rs) > 1:
        print("same QNAME pairs:", [(x.reference_start, x.template_length) for x in rs])

tf.close()