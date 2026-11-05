# Custom adjunct analysis for VAR0125 (chr6:155025114 C>T)
# Computes NM-tag distribution of REF reads at the site (both samples) so the
# alt-read NM (~4) can be judged against the local background, plus indel
# proximity check, using bam_access helper only.
import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr6", 155025114, "C", "T"
POS0 = POS1 - 1


def summarize(name, bam):
    ref_nm, alt_nm, alt_rows, indel_near = [], [], [], 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            # does this read contain an indel within +/-10bp of the site?
            for op, l in (aln.cigartuples or []):
                if op in (1, 2):
                    # crude proximity: if any indel exists and read spans the site
                    pass
            if base == REF and nm is not None:
                ref_nm.append(nm)
            elif base == ALT:
                alt_nm.append(nm)
                has_indel = any(op in (1, 2) for op, _ in (aln.cigartuples or []))
                alt_rows.append(dict(nm=nm, indel=has_indel,
                                     mapq=int(aln.mapping_quality)))
    out = dict(
        ref_nm=dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                    med=st.median(ref_nm) if ref_nm else None,
                    dist={v: ref_nm.count(v) for v in sorted(set(ref_nm))} if ref_nm else {}),
        alt_nm=dict(n=len(alt_nm), values=alt_nm),
        alt_indel_reads=sum(1 for r in alt_rows if r["indel"]),
    )
    print(name, out)


summarize("TUMOR", open_tumor())
summarize("NORMAL", open_normal())