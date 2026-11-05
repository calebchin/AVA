#!/usr/bin/env python
"""Round 4: CIGAR/sequence comparison of the 6 alt reads vs reference over 21756060-21756085."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

names = ["K00139:315:HKKFGBBXX:7:1124:20376:13623",
         "K00139:315:HKKFGBBXX:3:1227:3070:43949",
         "K00139:315:HKKFGBBXX:7:2208:10713:4762",
         "K00139:315:HKKFGBBXX:7:2110:1304:36565",
         "K00139:315:HKKFGBBXX:1:1218:13515:12779",
         "K00139:315:HKKFGBBXX:7:1121:3273:14308"]

bam = bam_access.open_tumor()
for col in bam.pileup("chr19", 21756071, 21756072, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != 21756071:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_name in names:
            print("\n==", aln.query_name, "start", int(aln.reference_start),
                  "rev", aln.is_reverse, "cigar", aln.cigarstring)
            seq, quals = aln.query_sequence, aln.query_qualities
            refpos = int(aln.reference_start)
            qi = 0
            for op, ln in aln.cigartuples:
                if op == 0:  # M/=
                    if refpos <= 21756085 and refpos + ln >= 21756055:
                        s, e = refpos, refpos + ln
                        qs = qi
                    for k in range(ln):
                        rp, qj = refpos + k, qi + k
                        if 21756055 <= rp <= 21756085:
                            q = int(quals[qj]) if quals is not None else None
                            print(f"   {rp+1} ref?read={seq[qj]} BQ={q}")
                    refpos += ln; qi += ln
                elif op == 1:  # I
                    if 21756055 <= refpos <= 21756085:
                        print(f"   INS@{refpos+1} inserted={seq[qi:qi+ln]}")
                    qi += ln
                elif op == 2:  # D
                    if 21756055 <= refpos <= 21756085 or refpos + ln >= 21756055:
                        print(f"   DEL@{refpos+1} len={ln}")
                    refpos += ln
                elif op == 4:
                    qi += ln
                elif op == 5:
                    refpos += ln
                else:
                    break
bam.close()

# reference sequence for 21756055-21756085 via pileup consensus is not available;
# instead print read-aligned ref context from a clean ref read (NM=0)
bam = bam_access.open_tumor()
for col in bam.pileup("chr19", 21756071, 21756072, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != 21756071:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_name in names:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            continue
        if nm == 0 and not aln.is_reverse and int(aln.reference_start) < 21756055:
            seq, quals = aln.query_sequence, aln.query_qualities
            refpos = int(aln.reference_start); qi = 0
            seg = []
            for op, ln in aln.cigartuples:
                if op == 0:
                    if refpos <= 21756085 and refpos + ln >= 21756055:
                        for k in range(ln):
                            rp = refpos + k
                            if 21756055 <= rp <= 21756085:
                                seg.append(f"{rp+1}{seq[qi+k]}")
                    refpos += ln; qi += ln
                elif op == 1:
                    qi += ln
                elif op == 2:
                    refpos += ln
                else:
                    break
            print("REF read:", " ".join(seg))
            break
bam.close()