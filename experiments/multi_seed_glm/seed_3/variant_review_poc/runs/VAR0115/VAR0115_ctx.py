#!/usr/bin/env python
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 55767455, "T", "A"
P0 = POS - 1

def base_at(r, pos):
    refpos = r.reference_start; qoff = 0
    for op, l in (r.cigartuples or []):
        if op in (0, 7, 8):
            if refpos <= pos < refpos + l:
                return r.query_sequence[qoff + (pos - refpos)]
            refpos += l; qoff += l
        elif op in (1, 4):
            qoff += l
        elif op in (2, 3):
            refpos += l if op == 2 else 0
    return None

def build_refmap(bam):
    refmap = {}
    W = 200
    for col in bam.pileup(CHROM, P0 - W, P0 + W, stepper="all",
                          min_base_quality=25, ignore_overlaps=False):
        rpos0 = col.reference_pos
        counts = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.mapping_quality < 30 or aln.is_secondary or aln.is_supplementary:
                continue
            b = aln.query_sequence[pr.query_position]
            counts[b] += 1
        if counts:
            refmap[rpos0] = counts.most_common(1)[0][0]
    return refmap

def run():
    for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
        bam = opener()
        reads = [r for r in bam.fetch(CHROM, P0, P0 + 1)
                 if not r.is_secondary and not r.is_supplementary]
        refmap = build_refmap(bam)
        print(f"===== {name} =====")
        # indel / cigar patterns near the site (any indel within +-80bp)
        indel_counts = collections.Counter()
        cigar_by_group = collections.defaultdict(collections.Counter)
        extra_mm = collections.defaultdict(list)  # (altFlag, mqBin) -> list of (refpos-P0, refbase->readbase)
        for r in reads:
            mq = r.mapping_quality
            mqbin = "MQ>=30" if mq >= 30 else "MQ<30"
            b_here = base_at(r, P0)
            refpos = r.reference_start; qoff = 0
            ops_summary = []
            for op, l in (r.cigartuples or []):
                if op in (1, 2):
                    if abs(refpos - P0) <= 80:
                        indel_counts[(op, l, abs(refpos - P0)) ] += 1
                    if op == 1: ops_summary.append(f"{l}I@{refpos-P0:+d}")
                    else: ops_summary.append(f"{l}D@{refpos-P0:+d}")
                if op in (0, 7, 8):
                    for i in range(l):
                        rp = refpos + i
                        if rp in refmap and rp != P0:
                            rb = refmap[rp]; qb = r.query_sequence[qoff + i]
                            if qb and qb.upper() != rb.upper():
                                extra_mm[(b_here == ALT, mqbin)].append((rp - P0, f"{rb}>{qb}"))
                    refpos += l; qoff += l
                elif op == 1:
                    qoff += l
                elif op in (2, 3):
                    refpos += l
                elif op == 4:
                    qoff += l
        print("indels within +-80bp (op,len,dist): ", dict(indel_counts))
        print("other mismatches, grouped:")
        for k in sorted(extra_mm):
            c = collections.Counter(extra_mm[k])
            print("  isAlt=%s %s: %s" % (k[0], k[1], dict(sorted(c.items(), key=lambda kv: kv[0][0]))))
        # sequence context: alt reads' bases at variant +-30bp vs reference
        # and alt reads by fragment start & mate pairing
        fragpos = collections.defaultdict(list)
        for r in reads:
            b_here = base_at(r, P0)
            if b_here == ALT:
                fragpos[r.query_name].append((r.is_read2, r.next_reference_start, r.mapping_quality, base_at(r, P0)))
        # read bases around variant on one representative high-mq alt read
        hi = [r for r in reads if base_at(r, P0) == ALT and r.mapping_quality >= 30]
        if hi:
            r = hi[0]
            refpos = r.reference_start; qoff = 0
            ctx = []
            for op, l in (r.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(l):
                        rp = refpos + i
                        if abs(rp - P0) <= 15:
                            qb = r.query_sequence[qoff + i]
                            rb = refmap.get(rp, "?")
                            if qb and qb.upper() != rb.upper():
                                ctx.append(f"{rp-P0:+d}{rb}>{qb}")
                    refpos += l; qoff += l
                elif op == 1:
                    qoff += l
                elif op in (2, 3):
                    refpos += l
                elif op == 4:
                    qoff += l
            print("high-MQ alt read (start %d, len %d) read-seq vs consensus diffs within +-15bp:" % (r.reference_start, r.query_alignment_length), ctx)
            print("   read start:", r.reference_start, "cigar:", r.cigarstring)
        lo = [r for r in reads if base_at(r, P0) == ALT and r.mapping_quality < 30]
        for r in lo[:3]:
            refpos = r.reference_start; qoff = 0
            ctx = []
            for op, l in (r.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(l):
                        rp = refpos + i
                        if abs(rp - P0) <= 20:
                            qb = r.query_sequence[qoff + i]
                            rb = refmap.get(rp, "?")
                            if qb and qb.upper() != rb.upper():
                                ctx.append(f"{rp-P0:+d}{rb}>{qb}")
                    refpos += l; qoff += l
                elif op == 1:
                    qoff += l
                elif op in (2, 3):
                    refpos += l if op != 3 else l
                elif op == 4:
                    qoff += l
            print("low-MQ alt read start=%d MQ=%d cigar=%s diffs within +-20bp:" % (r.reference_start, r.mapping_quality, r.cigarstring), ctx)
        # reference bases near site from consensus (context)
        ctx_ref = "".join(refmap.get(P0 + d, "?") for d in range(-15, 16))
        print("consensus sequence context (variant bracketed):", ctx_ref[:15] + "[" + ctx_ref[15] + "]" + ctx_ref[16:])
        bam.close()

run()