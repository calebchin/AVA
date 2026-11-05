import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

def md_ref(a):
    """Reconstruct per-ref-slot (refbase, readbase) from cigar + MD (no fasta,
    empirically we determine whether MD letters are read- or ref-bases)."""
    # build cigar ref/query mapping first
    slots = []   # list of (ref0, qpos or None)
    rpos = a.reference_start
    qpos = 0
    for op, ln in a.cigartuples:
        if op == 4:      # soft clip: no ref, no q in alignment
            continue
        if op == 0 or op == 7 or op == 8:   # M/=/X
            for i in range(ln):
                slots.append((rpos, qpos)); rpos += 1; qpos += 1
        elif op == 1:    # insertion
            qpos += ln
        elif op == 2:    # deletion
            for i in range(ln):
                slots.append((rpos, None)); rpos += 1
        else:
            pass
    md = a.get_tag('MD') if a.has_tag('MD') else None
    # parse MD; NOTE: determine convention empirically afterwards, store raw
    return slots, md, a.reference_start, a.cigartuples

bam = bam_access.open_tumor()
for a in bam.pileup('chr9', 32260557, 32260558, truncate=True, stepper='nofilter',
                    max_depth=1000000, min_base_quality=0):
    if a.reference_pos != 32260557:
        continue
    for pr in a.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if aln.is_secondary or aln.is_supplementary:
            continue
        seq = aln.query_sequence or ''
        base = seq[qpos].upper() if (qpos is not None and seq) else '?'
        slots, md, s0, _ = md_ref(aln)
        d_pos = [(op, l) for op, l in (aln.cigartuples or []) if op == 2]
        d_refs = []
        rpos = aln.reference_start
        for op, ln in aln.cigartuples:
            if op == 2:
                d_refs.append(rpos)
            if op in (0, 2, 3, 7, 8):
                rpos += ln
        print(f"base={base} strand={'-' if aln.is_reverse else '+'} qpos={qpos} "
              f"start0b={aln.reference_start} cigar={aln.cigarstring} MD={md} NM={aln.get_tag('NM')} "
              f"bq={aln.query_qualities[qpos] if aln.query_qualities else None} "
              f"D_refs(0b)={d_refs}", aln.query_name)
        # observed read base per ref slot 551..563
        smap = {}
        for r, q in slots:
            if q is not None:
                smap[r] = seq[q].upper() if q < len(seq) else '?'
        line = []
        for r in range(32260551, 32260564):
            rv = smap.get(r, '-')
            line.append(f"{r}:{rv}")
        print("      obs:", ' '.join(line))
bam.close()