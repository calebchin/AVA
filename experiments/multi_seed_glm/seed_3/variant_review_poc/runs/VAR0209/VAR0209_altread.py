import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access as ba

POS0 = 31051727 - 1  # 0-based ref position of the candidate base
comp = str.maketrans("ACGTacgtN", "TGCAtgcaN")
tum = ba.open_tumor()
c = collections.Counter()
details = []
end_hist = collections.Counter()
for r in tum.fetch("chr22", POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    end_hist[r.reference_end] += 1
    qp = None
    for q, rp in r.get_aligned_pairs():
        if rp == POS0:
            qp = q
            break
    if qp is None:
        c["<none>"] += 1
        continue
    b = r.query_sequence[qp]
    aligned = b.translate(comp) if r.is_reverse else b
    c[aligned] += 1
    if aligned.upper() == "G":
        details.append((r, qp))
print("aligned bases at site:", dict(c))
for r, qp in details:
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    md = r.get_tag("MD") if r.has_tag("MD") else None
    print()
    print("ALT READ:", r.query_name)
    print("  cigar=%s ref=%d-%d seq_len=%d rev=%s" % (r.cigarstring, r.reference_start+1, r.reference_end, len(r.query_sequence), r.is_reverse))
    print("  qpos=%d dist_to_5p_end=%d dist_to_3p_end=%d" % (qp, qp, len(r.query_sequence)-1-qp))
    print("  bq_at_site=%d mapq=%d proper=%s dup=%s" % (r.query_qualities[qp], r.mapping_quality, r.is_proper_pair, r.is_duplicate))
    print("  NM=%s MD=%s" % (nm, md))
    print("  stored seq around qpos:", r.query_sequence[max(0, qp-8):qp+8])
    print("  stored bases from qpos to read end:", r.query_sequence[qp:])
    print("  mate_start=%s tlen=%d" % (r.next_reference_start+1 if r.next_reference_start >= 0 else None, r.template_length))
print()
print("read reference_end histogram around site (1-based +1 = exclusive ends):")
for ep, cnt in sorted(end_hist.items()):
    if abs(ep - 1 - POS0) <= 5:
        print("  reads ending after ref pos %d (site+%+d): %d" % (ep, ep-1-(POS0+1), cnt))
# Also: how many tumor reads START at or within 3bp after the site
start_hist = collections.Counter()
for r in tum.fetch("chr22", POS0, POS0 + 200):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.reference_start + 1 == POS0 + 1:
        start_hist["starts_at_site"] += 1
print("reads starting exactly at site (1-based %d): %d" % (POS0+1, start_hist["starts_at_site"]))