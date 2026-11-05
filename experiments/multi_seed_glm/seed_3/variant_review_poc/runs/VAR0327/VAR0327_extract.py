import os, sys, json, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1 = "chr5", 77993444
POS0 = POS1 - 1
FLANK = 60

def summarize(tag, bam):
    print(f"== {tag} local window chr5:{POS1-FLANK}-{POS1+FLANK}")
    # per-position base counts from primary non-dup reads
    counts = {}
    for col in bam.pileup(CHROM, POS0-FLANK, POS0+FLANK, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        indels = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                c[aln.query_sequence[qpos].upper()] += 1
            if pr.indel:
                indels[("ins" if pr.indel > 0 else "del", abs(pr.indel))] += 1
        counts[col.reference_pos] = (c, dict(indels))
    # report positions deviating from dominant base
    refseq_known = {POS0: "C"}
    devs = []
    for p, (c, indels) in sorted(counts.items()):
        if not c or sum(c.values()) < 20:
            continue
        tot = sum(c.values())
        dom, dn = c.most_common(1)[0]
        nonref = {}
        for b, n in c.items():
            if b != dom:
                nonref[b] = n
        if (dn / tot < 0.95) or indels:
            devs.append((p+1, dom, dn, tot, nonref, indels))
    for d in devs:
        print(f"  pos={d[0]} dom={d[1]} n={d[2]}/{d[3]} nonref={{', '.join(f'{b}:{n}' for b,n in d[4].items())}} indels={d[5]}")
    if not devs:
        print("  no positions with >5% non-dominant bases or indels in window")
    # mismatch positions per read at the locus itself
    print(f"  -- per-read mismatch detail {tag} at chr5:{POS1}")
    mispos = Counter(); cigarops = Counter(); nms = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            cigarops[str(aln.cigartuples)] += 1
            try:
                nms.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
            for qp, rp in aln.get_aligned_pairs():
                if qp is None or rp is None:
                    continue
                q = aln.query_sequence[qp].upper()
                # compare against dominant reference allele at this window (use pileup dominant across BOTH? just record query base)
                if abs(rp - POS0) <= 6:
                    mispos[(rp-POS0, q)] += 1
    print(f"  CIGARs: {dict(cigarops)}")
    print(f"  NM: n={len(nms)} med={st.median(nms) if nms else None} cnt={dict(Counter(nms))}")
    print(f"  query bases near site (offset from locus, base): {dict(sorted(mispos.items()))}")

bt = bam_access.open_tumor()
summarize("TUMOR", bt); bt.close()
bn = bam_access.open_normal()
summarize("NORMAL", bn); bn.close()
