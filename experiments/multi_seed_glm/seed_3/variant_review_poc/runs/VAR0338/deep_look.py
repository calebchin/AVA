#!/usr/bin/env python
"""Deep-dive on VAR0338 chr7:97951035 T>C: context, CIGARs, ref NM distribution."""
import os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 97951035  # 1-based
POS0 = POS - 1

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"=== {name} ===")
    # reference sequence context +/- 15 via fetch
    try:
        seq = bam.fetch(CHROM, POS0 - 15, POS0 + 15).get_reference_sequence().upper()
        print(f"ref ctx[{POS0-15}:{POS0+15}] = {seq} (ref base at idx15 = {seq[15] if len(seq)>15 else '?'})")
    except Exception as e:
        print("fetch seq err:", e)
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            # indels within a few bp of this column in this alignment
            indels = []
            refpos = aln.reference_start
            for op, l in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    refpos += l
                elif op == 1:
                    if 5 >= abs(refpos - POS0) >= 0:
                        indels.append(f"I{l}@ref{refpos}")
                elif op == 2:
                    if 5 >= abs(refpos - POS0) >= 0:
                        indels.append(f"D{l}@ref{refpos}")
                    refpos += l
            rows.append((base, bq, int(aln.mapping_quality), bool(aln.is_reverse),
                         qpos, aln.query_length, nm, aln.cigarstring, aln.query_name,
                         aln.reference_start, indels, bool(aln.is_proper_pair),
                         aln.template_length))
    refs = [r for r in rows if r[0] != "C"]
    alts = [r for r in rows if r[0] == "C"]
    print(f"total={len(rows)} reflike={len(refs)} altC={len(alts)}")
    ref_nm = [r[6] for r in refs if r[6] is not None]
    if ref_nm:
        print(f"ref NM: med={st.median(ref_nm)} mean={st.mean(ref_nm):.2f} "
              f"dist={dict(sorted(collections.Counter(ref_nm).items()))}")
    ref_mq = collections.Counter(r[2] // 10 * 10 for r in refs)
    print(f"ref MQ bins: {dict(sorted(ref_mq.items()))}")
    for r in alts:
        base, bq, mq, rev, qpos, qlen, nm, cigar, qname, rstart, indels, pp, tlen = r
        print(f"  ALT {qname} base={base} bq={bq} mq={mq} rev={rev} qpos={qpos}/{qlen} "
              f"nm={nm} from_rstart={rstart} tlen={tlen} proper={pp} indelsNear={indels}")
        print(f"      cigar={cigar}")
    bam.close()