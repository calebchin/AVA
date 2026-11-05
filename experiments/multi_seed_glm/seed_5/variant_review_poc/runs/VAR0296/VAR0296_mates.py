#!/usr/bin/env python
"""Mate-consistency and end-distance baseline checks for VAR0296."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 89392027 - 1
REF, ALT = "T", "A"

# Build index of reads covering site by name, per sample
def build(bam):
    idx = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            base = bq = qpos = rlen = None
            if q is not None and a.query_sequence is not None:
                base = a.query_sequence[q].upper()
                bq = int(a.query_qualities[q]) if a.query_qualities else None
                qpos, rlen = q, len(a.query_sequence)
            idx[a.query_name] = dict(base=base, bq=bq, qpos=qpos, rlen=rlen, rev=a.is_reverse,
                                     start=a.reference_start, mapq=int(a.mapping_quality), aln=a)
    return idx

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    idx = build(bam)
    alts = {n: d for n, d in idx.items() if d["base"] == ALT}
    print(f"== {label}: {len(idx)} reads at site, {len(alts)} ALT")
    # mate check: for each alt read, look up mate position, fetch mate, read base at POS0
    for n, d in sorted(alts.items()):
        a = d["aln"]
        mate_base = mate_bq = mate_dist = mate_rlen = mate_qpos = "n/a"
        if a.next_reference_start >= 0:
            # fetch mate at the site if mate covers it
            try:
                seg = None
                for r in bam.fetch(contig=CHROM, start=POS0, end=POS0 + 1):
                    if r.query_name == n and r.is_read2 != a.is_read2:
                        seg = r
                        break
                if seg is not None:
                    # translate ref pos -> query pos on mate
                    pairs = seg.get_aligned_pairs(matches_only=False)
                    qp = None
                    for rp, q in pairs:
                        if rp == POS0 and q is not None:
                            qp = q
                            break
                    if qp is not None and seg.query_sequence:
                        mate_base = seg.query_sequence[qp].upper()
                        mate_bq = int(seg.query_qualities[qp]) if seg.query_qualities else None
                        mate_qpos = qp
                        mate_dist = min(qp, len(seg.query_sequence) - 1 - qp)
                        mate_rlen = len(seg.query_sequence)
                    else:
                        mate_base = "DEL/SKIP-other"
                else:
                    mate_base = "mate-not-at-site"
            except Exception as e:
                mate_base = f"err:{e}"
        print(f"  ALT {n} start={d['start']} rev={d['rev']} qpos={d['qpos']}/{d['rlen']} bq={d['bq']} | mate base={mate_base} bq={mate_bq} qpos={mate_qpos}/{mate_rlen} end_dist={mate_dist}")
    # ref reads: per read-length end_dist baseline
    refs = [d for d in idx.values() if d["base"] == REF and d["qpos"] is not None]
    from collections import Counter
    lens = Counter(d["rlen"] for d in refs)
    print("  REF read-length histogram:", dict(sorted(lens.items())))
    for L in sorted({d["rlen"] for d in refs}):
        group = [min(d["qpos"], L - 1 - d["qpos"]) for d in refs if d["rlen"] == L]
        print(f"    rlen={L}: n={len(group)} end_dist med={st.median(group):.0f} frac<=10={sum(e<=10 for e in group)/len(group):.2f}")
    all_ed = [min(d["qpos"], d["rlen"] - 1 - d["qpos"]) for d in refs]
    print(f"  REF end_dist: n={len(all_ed)} frac<=10={sum(e<=10 for e in all_ed)/len(all_ed):.3f} frac<=30={sum(e<=30 for e in all_ed)/len(all_ed):.3f}")
    bam.close()

# Also: overlap-consistent alt reads? count pairs where BOTH mates at site carry alt
print("\n== Summary counts already printed.")