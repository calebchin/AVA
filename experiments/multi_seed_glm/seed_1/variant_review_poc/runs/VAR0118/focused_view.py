#!/usr/bin/env python
"""VAR0118 view 4: full-length mismatch profile of every read that shows the upstream
   offset(-8) C mismatch, vs read-derived consensus; plus their MAPQ/NM/MQ0 status and
   whether the site A co-occurs; also full-read consensus coverage per read."""
import os, sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr7", 77064413
res = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # pass 1: consensus over +/-60
    LO, HI = POS1 - 60, POS1 + 60
    counts = {p: collections.Counter() for p in range(LO - 1, HI)}
    site_reads = []
    for col in bam.pileup(CHROM, LO - 1, HI, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (LO - 1 <= p < HI):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else 0
            if bq >= 30:
                counts[p][b] += 1
            if p == POS1 - 1:
                site_reads.append((aln, qp, b, bq))
    cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if c}

    def mismatches(aln):
        mm = []
        seq, quals = aln.query_sequence, aln.query_qualities
        qpos, rpos = 0, aln.reference_start
        for op, l in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(l):
                    cb = cons.get(rpos + i)
                    if cb and seq[qpos + i].upper() != cb:
                        mm.append((rpos + i - POS1, seq[qpos + i].upper(), cb,
                                   int(quals[qpos + i]) if quals else None))
                qpos += l; rpos += l
            elif op == 1:
                qpos += l
            elif op == 2:
                rpos += l
            elif op == 4:
                qpos += l
            elif op in (3, 6):
                rpos += l
        return mm

    rows = []
    for aln, qp, b, bq in site_reads:
        # only reads that cover offset -8 (= 1-based POS1-7)
        rows.append(dict(
            site_base=b, site_bq=bq, mapq=int(aln.mapping_quality),
            nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
            strand="rev" if aln.is_reverse else "fwd",
            read_len=len(aln.query_sequence),
            span=(int(aln.reference_start) - POS1, int(aln.reference_end) - POS1),
            mismatches=mismatches(aln),
        ))
    covers_m8 = [r for r in rows if r["span"][0] <= -8 < r["span"][1]]
    m8c = [r for r in covers_m8 if any(m[0] == -8 and m[1] == "C" for m in r["mismatches"])]
    m8t = [r for r in covers_m8 if any(m[0] == -8 for m in r["mismatches"]) is False]
    res[tag] = dict(
        n_site_reads=len(rows),
        n_cover_m8=len(covers_m8),
        m8_C_reads=[dict(site=r["site_base"], bq=r["site_bq"], mapq=r["mapq"], nm=r["nm"],
                         strand=r["strand"], len=r["read_len"], mism=r["mismatches"])
                    for r in m8c],
        non_C_reads_with_any_mm=[dict(site=r["site_base"], strand=r["strand"], mapq=r["mapq"],
                                      mism=r["mismatches"]) for r in covers_m8 if r not in m8c
                                 and r["mismatches"]],
    )
    bam.close()

print(json.dumps(res, indent=2, default=str))