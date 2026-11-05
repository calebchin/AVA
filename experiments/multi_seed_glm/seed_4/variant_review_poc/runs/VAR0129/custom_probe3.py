#!/usr/bin/env python
"""Probe 3: mates of the 4 alt reads (do they exist and cover the site?), and
normal per-column counts at 57432684-93."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 57432683
names = {
 "K00139:315:HKKFGBBXX:7:1127:14702:26614",
 "K00139:315:HKKFGBBXX:3:1225:7567:48221",
 "K00139:315:HKKFGBBXX:1:1101:17686:11144",
 "K00139:315:HKKFGBBXX:7:2226:8176:27898",
}

# collect full alignment objects of alt reads
bam = bam_access.open_tumor()
alts = {}
for aln in bam.fetch(CHROM, POS0 - 80, POS0 + 80):
    if aln.query_name in names and not aln.is_secondary and not aln.is_supplementary:
        alts[aln.query_name] = aln

print("alt read mates:")
for qn, a in alts.items():
    try:
        m = bam.mate(a)
        info = dict(mate_pos=m.reference_start + 1, mate_end=m.reference_end, mate_rev=m.is_reverse,
                    mate_len=m.query_length, r1=m.is_read1)
        covers = m.reference_start is not None and m.reference_start <= POS0 < (m.reference_end or 0)
        # mate base at the variant if covered
        if covers:
            rp = m.reference_start; qp = 0; mb = mbq = None
            for op, ln in (m.cigartuples or []):
                if op in (0, 7, 8):
                    if rp <= POS0 < rp + ln:
                        mb = m.query_sequence[qp + (POS0 - rp)].upper()
                        mbq = int(m.query_qualities[qp + (POS0 - rp)])
                        break
                    rp += ln; qp += ln
                elif op == 1: qp += ln
                elif op in (2, 3): rp += ln
                elif op == 4: qp += ln
            info["mate_base_at_var"] = mb; info["mate_bq"] = mbq
        print(qn, "->", info)
    except Exception as e:
        print(qn, "-> mate:", type(e).__name__, e)
    # insert size of the site read itself
    print("   site read: tlen", a.template_length, "start", a.reference_start + 1, "end", a.reference_end, "flag", a.flag)
bam.close()

# normal columns
bam = bam_access.open_normal()
print("\nnormal per-column 57432684-93:")
for col in bam.pileup(CHROM, POS0, POS0 + 10, truncate=False, stepper="nofilter",
                      max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    c = collections.Counter()
    for pr in col.pileups:
        al = pr.alignment
        if al.is_secondary or al.is_supplementary or al.is_duplicate: continue
        q = pr.query_position
        if q is None or al.query_sequence is None: continue
        c[al.query_sequence[q].upper()] += 1
    tot = sum(c.values())
    cons = c.most_common(1)[0][0]
    nonc = c[cons]
    print(col.reference_pos + 1, cons, dict(c), "noncons:", tot - c[cons])
bam.close()