#!/usr/bin/env python3
# VAR0047 custom probe: local sequence context, alt-read mismatch positions,
# mate-level evidence, and strand/orientation detail for chr8:70554019 A>T.
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr8", 70554019, "A", "T"
POS0 = POS - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
    print(f"===== {name} =====")
    # reference context via a ref-holding read
    seq_ctx = None
    for r in bam.fetch(CHROM, POS0, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=False)
        if not rp:
            continue
        # find index of pos in reference positions
        try:
            idx = rp.index(POS0)
        except ValueError:
            continue
        s = r.query_sequence
        if s and idx is not None and idx < len(s):
            full = "".join(s[i] for i in range(max(0, idx-10), min(len(s), idx+11)))
            seq_ctx = full
            break
    print("context(+-10, from read with ref match):", seq_ctx)
    # homopolymer check: count consecutive same bases around center
    if seq_ctx and len(seq_ctx) == 21:
        c = seq_ctx[10]
        i = 10
        while i-1 >= 0 and seq_ctx[i-1] == c: i -= 1
        j = 10
        while j+1 < len(seq_ctx) and seq_ctx[j+1] == c: j += 1
        print(f"homopolymer run around center: {j-i+1} x {c}")

    alts, refs = [], []
    for r in bam.fetch(CHROM, POS0, POS):
        if not r.is_paired:
            pass
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=False)
        if POS0 not in rp:
            continue
        qi = rp.index(POS0)
        base = r.query_sequence[qi]
        bq = r.query_qualities[qi] if r.query_qualities else None
        entry = dict(base=base, bq=bq, mapq=r.mapping_quality, is_reverse=r.is_reverse,
                     nm=r.get_tag("NM") if r.has_tag("NM") else None,
                     pos_in_read=qi, read_len=r.query_length,
                     start=r.reference_start, flag=r.flag,
                     mate_pos=None, rnext=None)
        if r.is_paired:
            mp = r.next_reference_start
            entry["mate_pos"] = mp
            entry["tlen"] = r.template_length
        if base == ALT:
            alts.append(entry)
        else:
            refs.append(entry)

    print(f"depth-with-pos-in-read={len(alts)+len(refs)} alts={len(alts)}")
    for a in alts:
        # find aligned mismatches vs ref by walking the read aligned pairs
        mism = [ (rp_, rb) for rp_, rb in zip(r.get_reference_positions(), r.query_sequence)
                 if rp_ is not None and rb != REF and rp_ != POS0 and not rb.isalpha() == False ]
        print(alts)
        break
    for i, a in enumerate(alts):
        print(f"ALT{i}: base={a['base']} bq={a['bq']} mapq={a['mapq']} rev={a['is_reverse']} nm={a['nm']} pos_in_read={a['pos_in_read']}/{a['read_len']} start={a['start']} mate_pos={a['mate_pos']} tlen={a['tlen']}")
    print("ref BQ med:", st.median([x['bq'] for x in refs]) if refs else None)
    rev = sum(1 for x in refs if x['is_reverse']); print("ref fwd/rev:", len(refs)-rev, "/", rev)
    # alt read mismatch positions in read
    # rebuild alt list fresh to get full alignment
    alts2 = []
    for r in bam.fetch(CHROM, POS0, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=False)
        if POS0 not in rp:
            continue
        qi = rp.index(POS0)
        if r.query_sequence[qi] == ALT:
            mism = [(p, b) for p, b in zip(rp, r.query_sequence) if p is not None and b != REF and p != POS0]
            alts2.append(dict(start=r.reference_start, rev=r.is_reverse, nm=r.get_tag('NM') if r.has_tag('NM') else None,
                              mism_offsets=[p - r.reference_start for p, _ in mism],
                              mism=[(p, b) for p, b in mism]))
    print("--- ALT read mismatch detail vs REF(A) ---")
    for a in alts2:
        print(a)