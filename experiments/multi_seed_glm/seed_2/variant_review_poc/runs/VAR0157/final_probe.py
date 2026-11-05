# Focused checks: (1) fragment-start sharing among all reads at site;
# (2) identity/edge-position of the two neighbor-mismatch reads (T at -7, A at +5);
# (3) end_dist distribution comparison alt vs ref reverse reads.
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr15", 50509429

t = bam_access.open_tumor()
site = [a for a in t.fetch(CHROM, POS0, POS0 + 1)
        if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)
        and a.query_sequence is not None]
starts = Counter(a.reference_start for a in site)
print(f"distinct ref_starts at site: {len(starts)} across {len(site)} reads; "
      f"most common: {starts.most_common(6)}")

wide = list(t.fetch(CHROM, POS0 - 20, POS0 + 20))
nonref = []
for a in wide:
    if (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail
            or a.query_sequence is None):
        continue
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            continue
        if POS0 - 15 <= rp <= POS0 + 15:
            b = a.query_sequence[qp].upper()
            # expected ref base from pileup consensus (dominant base)
            # we detect mismatches only if clearly not the variant position
            exp = {POS0 - 7: "G", POS0 + 5: "C"}.get(rp)
            if exp and b != exp:
                qlen = a.query_length
                ed = min(qp, qlen - 1 - qp)
                nonref.append(dict(rp=rp - POS0, base=b, name=a.query_name[:34], qlen=qlen,
                                   mq=a.mapping_quality, rev=a.is_reverse, qpos=qp, end_dist=ed,
                                   bq=int(a.query_qualities[qp]), ref_start=a.reference_start))
print("\nneighbor-position mismatches (T at -7, A at +5 in tumor +/-15 window):")
for r in nonref:
    print("  ", r)

eds = {"alt": [], "ref_rev": [], "ref_fwd": []}
for a in site:
    qlen = a.query_length
    qpos = None
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qpos = qp
            break
    base = a.query_sequence[qpos].upper()
    ed = min(qpos, qlen - 1 - qpos)
    if base == "G":
        eds["alt"].append(ed)
    elif a.is_reverse:
        eds["ref_rev"].append(ed)
    else:
        eds["ref_fwd"].append(ed)
print("\nend_dist (nt from nearest read terminus):")
for k, v in eds.items():
    print(f"  {k}: n={len(v)} {sorted(v)}")
print("\nmate info for the 3 alt reads (same-fragment check):")
for a in site:
    if a.query_sequence is None:
        continue
    qpos = None
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qpos = qp
            break
    if qpos is not None and a.query_sequence[qpos].upper() == "G":
        print(f"  {a.query_name} start={a.reference_start} mate_start={a.next_reference_start} "
              f"mate_rev={a.mate_is_reverse} tlen={a.template_length} rev={a.is_reverse}")