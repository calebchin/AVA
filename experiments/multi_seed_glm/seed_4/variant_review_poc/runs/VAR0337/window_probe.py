import sys, os, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr10", 66126573
POS0 = POS1 - 1
FL = 100  # window half-width

def window_profile(name, bam):
    win = bam.pileup(CHROM, POS0 - FL, POS0 + FL, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True)
    cols = []
    for col in win:
        counts = collections.Counter()
        indels = collections.Counter()
        mq0 = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                indels["skip"] += 1
                continue
            counts[aln.query_sequence[qp].upper()] += 1
            if int(aln.mapping_quality) == 0:
                mq0 += 1
            if pr.indel != 0:
                indels[("indel", pr.indel)] += 1
        cols.append((col.reference_pos + 1, counts, indels, mq0))
    # summarize window
    n_other = 0
    for p, counts, indels, mq0 in cols:
        if p == POS1:
            print(f"{name} CENTER pos {p}: {dict(counts)} indels={dict(indels)} mq0={mq0}")
            continue
        tot = sum(counts.values())
        for b, c in counts.items():
            if tot and c/tot < 0.9:
                n_other += 1
    # print any column with mixed alleles or indels in +/- 10bp
    for p, counts, indels, mq0 in cols:
        if abs(p - POS1) <= 10 and (indels or (len(counts) > 1 and max(counts.values())/sum(counts.values()) < 0.95)):
            print(f"{name} NEAR pos {p}: {dict(counts)} indels={dict(indels)} mq0={mq0}")

window_profile("TUMOR", bam_access.open_tumor())
window_profile("NORMAL", bam_access.open_normal())
