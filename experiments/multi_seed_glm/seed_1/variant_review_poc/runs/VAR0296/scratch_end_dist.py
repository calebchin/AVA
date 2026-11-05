import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr1", 89392026, "T", "A"

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                out.append(dict(base=None)); continue
            qlen = aln.query_length or len(aln.query_sequence)
            out.append(dict(
                base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                qlen=qlen,
                end_dist=min(qpos, qlen - 1 - qpos),
            ))
    return out

def summarize(name, reads):
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    res = {name: {}}
    for tag, grp in (("ref", ref), ("alt", alt)):
        qs = sorted(r["qlen"] for r in grp)
        eds = sorted(r["end_dist"] for r in grp)
        n = len(grp)
        le30 = sum(1 for d in eds if d <= 30)
        # expected fraction of positions within 30bp of either end under uniform read coverage,
        # given the median read length
        med_len = qs[len(qs)//2] if qs else None
        res[name][tag] = dict(n=n, qlen_min=qs[0] if qs else None, qlen_max=qs[-1] if qs else None,
                              end_dist_min=eds[0] if eds else None,
                              end_dist_p25=eds[len(eds)//4] if eds else None,
                              end_dist_median=eds[len(eds)//2] if eds else None,
                              end_dist_p75=eds[(3*len(eds))//4] if eds else None,
                              end_dist_max=eds[-1] if eds else None,
                              frac_enddist_le30=round(le30/n, 4) if n else None,
                              median_qlen=med_len)
    return {name: res[name]}

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam)
    bam.close()
    print(json.dumps(summarize(label, reads), indent=1))