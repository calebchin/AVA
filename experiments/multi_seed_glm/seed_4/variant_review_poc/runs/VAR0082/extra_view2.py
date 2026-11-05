import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr9"
POS0 = 32260558 - 1
LO, HI = 32260538, 32260564  # ref positions (1-based) of interest

def aligned_pairs(aln):
    d = {}
    for rp, qpos in aln.get_aligned_pairs():
        if rp is None or qpos is None:
            continue
        d[rp] = qpos  # rp is 0-based ref
    return d

def show(tag, bam):
    print(f"===== {tag} =====")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            d = aligned_pairs(aln)
            # print a map refpos->base around the locus, noting gaps (deletions) and
            # insertions (ref pos skipped with extra query bases)
            seg = []
            prev_rp = None
            for rp in range(LO - 1, HI):
                if rp not in d:
                    seg.append(f"[{rp+1}:DEL]")
                    continue
                if prev_rp is not None and rp > prev_rp + 1:
                    seg.append(f"[INS after {prev_rp+1}]")
                q = d[rp]
                seg.append(aln.query_sequence[q].upper() if q is not None else "N")
                prev_rp = rp
            strand = "-" if aln.is_reverse else "+"
            gaps = sum(1 for rp in range(LO - 1, HI) if rp not in d)
            print(f"{tag} {base}{bq} {strand} start={aln.reference_start+1} nm={aln.get_tag('NM') if aln.has_tag('NM') else '?'} {aln.cigarstring} gaps_in_window={gaps} seq={ ''.join(seg) }")

for name, opener in [("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)]:
    bam = opener()
    show(name, bam)
    bam.close()
