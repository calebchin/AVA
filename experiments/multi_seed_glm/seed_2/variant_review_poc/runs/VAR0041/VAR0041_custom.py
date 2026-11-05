#!/usr/bin/env python
"""Custom per-read context analysis, single pass per sample, with retry.

For VAR0041 (chr1:187660701 A>C). Everything derived from the two alignment
files via bam_access only.
"""
import collections, sys, time

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 187660701, "A", "C"
POS0 = POS1 - 1


def nm(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def run_sample(bam, label):
    ref_reads, alt_reads = [], []
    for attempt in range(4):
        try:
            for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != POS0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    qpos = pr.query_position
                    if qpos is None or aln.query_sequence is None:
                        continue
                    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                        continue
                    base = aln.query_sequence[qpos].upper()
                    seq = aln.query_sequence
                    # collect all mismatched aligned positions for this read
                    mm = []
                    for qp2, rp2, rb in aln.get_aligned_pairs(with_seq=True):
                        if qp2 is None or rp2 is None or rb is None:
                            continue
                        if qp2 < 0 or qp2 >= len(seq):
                            continue
                        qb = seq[qp2].upper()
                        if qb and qb != rb.upper():
                            mm.append((rp2 + 1, qb, rb.upper()))
                    rec = dict(start=aln.reference_start, is_rev=aln.is_reverse,
                               nm=nm(aln), mapq=aln.mapping_quality, qpos=qpos,
                               qlen=aln.query_length or len(seq),
                               next_ref=aln.next_reference_start, mism=mm)
                    if base == REF:
                        ref_reads.append(rec)
                    elif base == ALT:
                        alt_reads.append(rec)
            break
        except Exception as e:  # noqa: BLE001
            time.sleep(3 + 5 * attempt)
            if attempt == 3:
                raise

    print(f"== {label} ==")
    ref_nms = collections.Counter(r["nm"] for r in ref_reads)
    print(f"REF n={len(ref_reads)} NM dist={dict(sorted(ref_nms.items()))}")
    print(f"ALT n={len(alt_reads)}")
    for r in alt_reads:
        var_mm = [m for m in r["mism"] if m[0] == POS1]
        extras = [m for m in r["mism"] if m[0] != POS1 and m[0] >= POS1 - 60]
        print(f"  start={r['start']} strand={'-' if r['is_rev'] else '+'} mapq={r['mapq']} "
              f"qpos={r['qpos']}/{r['qlen']-1} end_dist={min(r['qpos'], r['qlen']-1-r['qpos'])} "
              f"NM={r['nm']} next_ref={r['next_ref']} var_mm={var_mm} extra_mm<=60bp={extras}")
    # where do REF-read mismatches sit? (background noise floor + hotspot check)
    ref_mism = collections.Counter()
    ref_nm_positions = collections.Counter()
    for r in ref_reads:
        for m in r["mism"]:
            ref_mism[m[0]] += 1
    for r in ref_reads:
        if r["nm"] >= 1:
            ref_nm_positions[tuple(sorted(p for p, _, _ in r["mism"]))] += 1
    hot = {p: c for p, c in sorted(ref_mism.items()) if c >= 3}
    print(f"REF-read mismatch hotspots (>=3 of {len(ref_reads)} reads): {hot}")
    print(f"REF-read mismatch-position patterns: {dict(ref_nm_positions.most_common(6))}")
    # base quality / position of the 187660654 shared mismatch among REF reads
    n654 = ref_mism.get(187660654, 0)
    print(f"REF reads span 187660654 with mismatch T>C: {n654}")
    return ref_reads, alt_reads


t = bam_access.open_tumor()
n = bam_access.open_normal()
ref_t, alt_t = run_sample(t, "TUMOR")
ref_n, alt_n = run_sample(n, "NORMAL")
t.close(); n.close()
print("DONE-custom")