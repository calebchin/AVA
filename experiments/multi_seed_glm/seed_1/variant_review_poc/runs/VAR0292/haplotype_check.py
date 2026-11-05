"""Scratch: haplotype cross-tab. For each primary read at the candidate locus, decode the
base at the candidate AND at the offset+47 position (ref 105771479, per-locus independent
pileup), among reads that span BOTH. Also: independent per-position base counts at
105771479 with mapq, and counts of reads spanning both."""
import sys, collections as cl
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0292")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CPOS0 = 105771431   # candidate, 0-based
S2_0   = 105771478  # offset +47, 0-based

def base_at(bam, aln, target0):
    rs = aln.reference_start
    re_ = aln.reference_end
    if rs is None or re_ is None or not (rs <= target0 < re_):
        return None
    rpos = rs; qpos = 0
    for op, ln in aln.cigartuples:
        if op == 4:
            qpos += ln
        elif op in (0, 7, 8):
            if rpos <= target0 < rpos + ln:
                return aln.query_sequence[qpos + (target0 - rpos)].upper()
            rpos += ln; qpos += ln
        elif op == 1:
            qpos += ln
        elif op in (2, 3):
            rpos += ln
    return None

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    names = set()
    # gather reads at the candidate pileup
    cand = {}
    for col in bam.pileup("chr14", CPOS0, CPOS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != CPOS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            cand[aln.query_name] = (aln.query_sequence[qp].upper(),
                                    int(aln.mapping_quality),
                                    "-" if aln.is_reverse else "+",
                                    aln)
    tab = cl.Counter(); cov_both = 0
    for name, (b, q, strand, aln) in cand.items():
        s2 = base_at(bam, aln, S2_0)
        if s2 is None:
            continue
        cov_both += 1
        tab[(b, s2)] += 1
        if s2 == "T":
            print(f"  [{tag}] read covering both: cand={b} S2={s2} mapq={q} strand={strand}")
    print(f"=== {tag}: reads at candidate={len(cand)}, covering both={cov_both}, haplotypes={dict(tab)}")
    # independent pileup at S2
    s2c = cl.Counter(); s2mq = []
    for col in bam.pileup("chr14", S2_0, S2_0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != S2_0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            s2c[b] += 1
            if b == "T":
                s2mq.append(int(aln.mapping_quality))
    # how many S2-T reads also cover the candidate?
    s2t_candcover = 0
    for col in bam.pileup("chr14", S2_0, S2_0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != S2_0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() == "T":
                if base_at(bam, aln, CPOS0) is not None:
                    s2t_candcover += 1
    print(f"  [{tag}] S2(105771479) counts={dict(s2c)} n_T={sum(s2mq)} T-mapq={sorted(s2mq)} "
          f"S2-T reads also covering candidate={s2t_candcover}")
    bam.close()