"""VAR0222 custom read-level views (my copy, workspace-confined).

Additions over the shared extractor:
  - reference-read NM baseline (is NM 2-5 on alt reads abnormal?)
  - per-mismatch coordinates on the alt reads (are extra mismatches near the alt base?)
  - read length / fragment-start spread and read sequence context around the locus
Only reads the alignment files via the shared bam_access helper. No labels.
"""
import os
import sys
import statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS, REF, ALT = "chr1", 183067824, "G", "T"
POS0 = POS - 1

print("=== TUMOR ===")
bam = bam_access.open_tumor()
alt_rows, ref_nms, ref_bqs = [], [], []
mismatch_pos_relative = []
for col in bam.pileup(CHROM, POS0 - 75, POS0 + 75, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        rlen = aln.query_length
        end_dist = min(qpos, rlen - 1 - qpos)
        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
        row = dict(base=base, bq=bq, mapq=aln.mapping_quality, strand="+" if not aln.is_reverse else "-",
                   rlen=rlen, end_dist=end_dist, nm=nm, dup=aln.is_duplicate,
                   start=aln.reference_start, qpos_frac=round(qpos / max(rlen - 1, 1), 2))
        if base == ALT:
            alt_rows.append(row)
        elif base == REF:
            ref_nms.append(nm)
            ref_bqs.append(bq)
            # collect mismatch positions on ref reads to see background error pattern
            mpq = aln.get_aligned_pairs(with_seq=True) if False else None
            for (qa, ra, sbase) in (aln.get_aligned_pairs(with_seq=True) or []):
                if qa is not None and sbase is not None and sbase.upper() != "N":
                    if aln.query_sequence[qa].upper() != sbase.upper() and abs(ra - POS0) <= 30:
                        mismatch_pos_relative.append((ra - POS0, aln.query_sequence[qa].upper(), sbase.upper()))

print(f"alt reads ({len(alt_rows)}):")
for r in sorted(alt_rows, key=lambda x: x["start"]):
    print("  ", r)
alt_nm = [r["nm"] for r in alt_rows if r["nm"] is not None]
print(f"ref reads: n={len(ref_nms)} NM med={st.median(ref_nms) if ref_nms else None} "
      f"mean={round(st.mean(ref_nms),2) if ref_nms else None} max={max(ref_nms) if ref_nms else None} "
      f"NM>=3: {sum(1 for n in ref_nms if n >= 3)}  NM>=2: {sum(1 for n in ref_nms if n >= 2)}")
print(f"ref BQ med={st.median(ref_bqs)} min={min(ref_bqs)}")
print(f"nearby mismatch events on ref reads (within 30bp of locus, first 40): {mismatch_pos_relative[:40]}")
print(f"  count={len(mismatch_pos_relative)} by offset: {Counter(o for o, a, r in mismatch_pos_relative)}")
print(f"  by event (altbase/refbase): {Counter((a, r) for o, a, r in mismatch_pos_relative)}")
bam.close()

print("=== NORMAL ===")
nbam = bam_access.open_normal()
n_ref = 0
n_alt_obs = 0
for col in nbam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                       max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        if base == ALT:
            n_alt_obs += 1
            n_ref += 1
            print("  NORMAL ALT read:", dict(bq=bq, mapq=aln.mapping_quality,
                  strand="+" if not aln.is_reverse else "-", start=aln.reference_start, dup=aln.is_duplicate))
        else:
            n_ref += 1
print(f"normal total={n_ref} alt={n_alt_obs}")
nbam.close()