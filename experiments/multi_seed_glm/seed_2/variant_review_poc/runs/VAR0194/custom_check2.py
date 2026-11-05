import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 152157933 - 1, "G", "T"

def is_primary(r):
    return (not r.is_secondary and not r.is_supplementary and not r.is_duplicate
            and not r.is_qcfail)

for sam, lab in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    reads = [r for r in sam.fetch(CHROM, POS, POS + 1) if is_primary(r)]
    depth = len(reads)
    alt = []; ref = 0; other = 0
    for r in reads:
        qp = r.query_alignment_start
        seq = r.query_sequence
        p = None
        if r.cigarstring:
            # map ref pos -> query pos
            rp = r.reference_start; q = 0
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):  # M/=/X
                    if rp <= POS < rp + ln:
                        p = q + (POS - rp); break
                    rp += ln; q += ln
                elif op in (2, 3):  # D N
                    if rp <= POS < rp + ln: break
                    rp += ln
                elif op in (1, 4):  # I S
                    q += ln
                else:
                    rp += ln if op == 6 else 0
            if p is not None and p < len(seq):
                b = seq[p]
                if b == ALT: alt.append(r)
                elif b == REF: ref += 1
                else: other += 1
    print(f"{lab}: primary_depth={depth} ref={ref} alt={len(alt)} other={other}")
    if lab == "tumor" and alt:
        for r in alt:
            qp = None; rp = r.reference_start; q = 0
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):
                    if rp <= POS < rp + ln: qp = q + (POS - rp); break
                    rp += ln; q += ln
                elif op in (2, 3):
                    if rp <= POS < rp + ln: break
                    rp += ln
                elif op in (1, 4): q += ln
            L = r.query_length
            print(f"  ALT read: qname={r.query_name} flag={r.flag} mate_start={r.next_reference_start+1} "
                  f"cigar={r.cigarstring} len={L} varQP={qp} distL={qp} distR={L-qp-1} "
                  f"BQ={r.query_qualities[qp]} MQ={r.mapping_quality} "
                  f"NM={r.get_tag('NM') if r.has_tag('NM') else None} "
                  f"MD={r.get_tag('MD') if r.has_tag('MD') else None}")
    # mates of alt reads: same qname, different start, that also cover POS
    if lab == "tumor":
        for r in alt:
            mates = [m for m in reads if m.query_name == r.query_name and m.reference_start != r.reference_start]
            for m in mates:
                # does the mate cover POS?
                covers = m.reference_start <= POS < m.reference_end
                b = None
                if covers:
                    rp2 = m.reference_start; q2 = 0; p2 = None
                    for op, ln in m.cigartuples:
                        if op in (0, 7, 8):
                            if rp2 <= POS < rp2 + ln: p2 = q2 + (POS - rp2); break
                            rp2 += ln; q2 += ln
                        elif op in (2, 3):
                            if rp2 <= POS < rp2 + ln: break
                            rp2 += ln
                        elif op in (1, 4): q2 += ln
                            # fallthrough
                    if p2 is not None and p2 < len(m.query_sequence):
                        b = m.query_sequence[p2]
                        print(f"  MATE of alt read: start={m.reference_start+1} covers=Yes base={b} BQ={m.query_qualities[p2]} "
                              f"MQ={m.mapping_quality} distL={p2} len={m.query_length} NM={m.get_tag('NM') if m.has_tag('NM') else None}")
                else:
                    print(f"  MATE of alt read: start={m.reference_start+1} covers=No (mate span {m.reference_start+1}-{m.reference_end})")

# also: overall context — count alt-T among primer/low quality: distribution of 'other' bases in tumor
sam = open_tumor()
reads = [r for r in sam.fetch(CHROM, POS, POS + 1) if is_primary(r)]
bases = {}
for r in reads:
    rp = r.reference_start; q = 0; p = None
    if r.cigartuples is None: continue
    for op, ln in r.cigartuples:
        if op in (0, 7, 8):
            if rp <= POS < rp + ln: p = q + (POS - rp); break
            rp += ln; q += ln
        elif op in (2, 3):
            if rp <= POS < rp + ln: break
            rp += ln
        elif op in (1, 4): q += ln
    if p is not None and p < len(r.query_sequence):
        bases[r.query_sequence[p]] = bases.get(r.query_sequence[p], 0) + 1
print("TUMOR primary base counts:", bases)