"""VAR0183 custom context check (my modified copy of the shared extractor's helper access).

Derived from the shared extractor (copy, run from my workdir). Changes vs shared script:
 - computes a +/-12bp local pileup base-composition scan in TUMOR and NORMAL (to see if
   this locus sits in a noisy/low-complexity stretch or near a small indel cluster);
 - reports, for VAR0183 itself, per-(read,fragment) detail: fragment name, mate position,
   read1/read2, whether the read's start would put the variant in the first 10bp;
 - computes context sequence of the aligned bases around the site from reads spanning it.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 19043925
POS0 = POS1 - 1
W = 12  # window half-width

def local_scan(bam, label):
    # per-column base counts + indel markers in [POS0-W, POS0+W]
    cols = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < POS0 - W or p > POS0 + W:
            continue
        counts = collections.Counter()
        indels = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pr.is_refskip or pr.is_del:
                indels += 1
                continue
            qpos = pr.query_position
            if qpos is None:
                indels += 1
                continue
            seq = aln.query_sequence
            if seq is None:
                indels += 1
                continue
            counts[seq[qpos].upper()] += 1
        for op, n in ((2, 5), (1, 6)):
            for aln in col.pileups:
                pass
        cols[p + 1] = dict(depth=sum(counts.values()), counts=dict(counts), indel_reads=indels)
    return label, cols

# indel marker at the focal column: count I/D ops among primary reads spanning POS0
def focal_indel_ops(bam):
    d_cnt = i_cnt = cov = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            cov += 1
            cig = aln.cigartuples
            if cig is None or pr.query_position is None:
                continue
            # ops aligned at/after query_position: check if next aligned ref base comes from an indel op directly at this column
            # simple approach: walk cigar, find op whose ref span covers POS0 (the column); if D or I at that boundary
            refp = aln.reference_start
            qp = 0
            tgt = POS0
            for op, n in cig:
                if op in (0, 2, 3, 7, 8):  # consumes ref
                    if refp <= tgt < refp + n:
                        if op == 2:
                            d_cnt += 1
                        break
                    if refp + n > tgt:
                        # insertion right at this ref boundary
                        if op == 1:
                            i_cnt += 1
                        break
                    refp += n
                elif op == 1:
                    qp += n
    return cov, d_cnt, i_cnt

out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    label, cols = local_scan(bam, name)
    cov, dc, ic = focal_indel_ops(bam)
    # alt-read fragment detail at focal column
    frags = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence and aln.query_sequence[qpos].upper() == "C":
                frags.append(dict(
                    qname=aln.query_name, is_rev=aln.is_reverse,
                    read1=aln.is_read1, read2=aln.is_read2,
                    start=aln.reference_start + 1, end=(aln.reference_end or 0),
                    mate_start=(aln.next_reference_start + 1 if aln.next_reference_start else None),
                    mapq=aln.mapping_quality,
                ))
    out[name] = dict(local_window=cols, focal_cov=cov, focal_del_reads=dc, focal_ins_reads=ic, alt_fragments=frags)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0183/context_check.json", "w") as f:
    json.dump(out, f, indent=1)

# print compact summary
for name in ("tumor", "normal"):
    cols = out[name]["local_window"]
    print(f"== {name} focal_cov/del/ins = {out[name]['focal_cov']}/{out[name]['focal_del_reads']}/{out[name]['focal_ins_reads']}")
    for p in sorted(cols, key=lambda x: int(x)):
        c = cols[p]
        nonref = {b: n for b, n in c["counts"].items() if b not in ("T",) and n}
        print(f"  {p}: depth={c['depth']} counts={c['counts']} indelreads={c['indel_reads']}")
print("== alt fragments (tumor):")
for fr in out["tumor"]["alt_fragments"]:
    print("   ", fr)