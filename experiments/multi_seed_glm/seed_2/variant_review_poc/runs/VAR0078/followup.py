#!/usr/bin/env python
"""Follow-up: minor-allele rows near candidate, and recurrence of the G>A pattern
at 75482482/75482484 across reads in tumor and normal."""
import json, sys, os
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 75482456, "T", "A"
POS0 = POS1 - 1
W = 40
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "followup.json")

def sc(aln):
    return sum(l for op, l in aln.cigartuples if op == 4) if aln.cigartuples else 0

def scan(bam, tag):
    pos_counts = {}
    read_mm = {}  # qname -> set of (refpos, altbase)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        rp = col.reference_pos
        if not (POS0 - W <= rp <= POS0 + W):
            continue
        cnt = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            cnt[aln.query_sequence[q].upper()] = cnt.get(aln.query_sequence[q].upper(), 0) + 1
        pos_counts[rp + 1] = cnt
    out_rows = []
    for p in sorted(pos_counts):
        d = sum(pos_counts[p].values())
        if p == POS1:
            continue
        refb = max(pos_counts[p].items(), key=lambda kv: kv[1])[0]
        for b, n in pos_counts[p].items():
            if b != refb and n / d >= 0.05:
                out_rows.append(dict(pos=p, ref=refb, base=b, n=n, depth=d, frac=round(n / d, 3)))
    # per-read mismatch recurrence at 75482482 / 75482484 in a +/-100bp window
    pat = {75482482: 0, 75482484: 0, 75482495: 0, 75482496: 0, 75482506: 0}
    reads_seen = 0
    pat_reads = 0
    for aln in bam.fetch(CHROM, POS1 - 100, POS1 + 100):
        if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if not aln.query_sequence or aln.query_sequence == "":
            continue
        reads_seen += 1
        ref = aln.get_reference_sequence()
        hit = False
        for pr_pair in aln.get_aligned_pairs(matches_only=True):
            qpos, rpos = pr_pair
            if rpos + 1 in pat:
                qb = aln.query_sequence[qpos].upper()
                rb = ref[rpos - aln.reference_start].upper()
                if qb != rb:
                    pat[rpos + 1] += 1
                    hit = True
        if hit:
            pat_reads += 1
    return dict(tag=tag, minor_rows=out_rows, mismatch_recurrence=pat,
                reads_scanned=reads_seen, reads_with_any=pat_reads)

res = {}
bt = bam_access.open_tumor(); res["tumor"] = scan(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); res["normal"] = scan(bn, "normal"); bn.close()
for s in ("tumor", "normal"):
    r = res[s]
    print(f"== {s.upper()} minor alleles (+/-{W}bp, frac>=0.05) ==")
    for row in r["minor_rows"]:
        print(f"  pos={row['pos']} {row['ref']}>{row['base']} n={row['n']}/{row['depth']} frac={row['frac']}")
    print(f"  mismatch recurrence over reads: {r['mismatch_recurrence']} of {r['reads_scanned']} reads scanned")
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2)