import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr15", 37614558-1, "T", "A"
WIN = list(range(POS0-15, POS0+16))

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"=== {tag} ===")
    singleton_A_reads = {}
    for aln in bam.fetch(CHROM, WIN[0], WIN[-1]+1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.query_sequence is None:
            continue
        mism = []   # (refpos, refbase, querybase, bq)
        indels = []
        has_alt = False
        for qpos, refp in aln.get_aligned_pairs(matches_only=True):
            if WIN[0] <= refp <= WIN[-1]:
                qb = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                rb = REF if refp == POS0 else None
                if qb != "A" and qb != "T" and qb not in ("G","C"):
                    pass
                if qpos is not None and qb != rb:
                    if refp == POS0:
                        has_alt = (qb == ALT)
                        if has_alt:
                            mism.append((refp+1, "REF", qb, bq, "ALT"))
                        else:
                            mism.append((refp+1, "REF", qb, bq))
                    else:
                        mism.append((refp+1, qb, bq))
                if qb == "A" and refp != POS0:
                    singleton_A_reads.setdefault(refp+1, []).append((aln.query_name, aln.is_reverse, int(aln.mapping_quality), bq))
        # indels near site
        for rpos, oplen in [(p, l) for p, l in zip(range(0,0), [])]: pass
        ct = aln.cigartuples or []
        rp = aln.reference_start
        for op, l in ct:
            if op in (1,2) and abs(rp - POS0) <= 15:
                indels.append((rp+1, "INS" if op==1 else "DEL", l))
            if op in (0,2,3,7,8):
                rp += l
        if mism or indels:
            print(f"read {aln.query_name} rev={aln.is_reverse} mapq={aln.mapping_quality} start={aln.reference_start} len={aln.query_length} NM={aln.get_tag('NM') if aln.has_tag('NM') else None}")
            print(f"   mismatches in window: {mism}")
            if indels: print(f"   indels near site: {indels}")
    print("singleton-A carriers by refpos (window):")
    for p in sorted(singleton_A_reads):
        print(f"   {p}: {singleton_A_reads[p]}")
    bam.close()
