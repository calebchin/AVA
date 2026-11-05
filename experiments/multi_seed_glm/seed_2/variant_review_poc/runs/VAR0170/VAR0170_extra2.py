import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
pos0 = 123356172
for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    af = opener()
    nonprim = []
    for r in af.fetch("chr8", pos0, pos0+1):
        if r.reference_start <= pos0 < r.reference_end and (r.is_secondary or r.is_supplementary or r.is_duplicate):
            qo = 0; ro = r.reference_start; qoff=None; base=None
            for op, ln in (r.cigartuples or []):
                if op in (0,7,8):
                    if ro <= pos0 < ro+ln: qoff = qo + (pos0-ro)
                    qo += ln; ro += ln
                elif op in (1,4): qo += ln
                elif op == 2: ro += ln
            if qoff is not None and r.query_sequence: base = r.query_sequence[qoff]
            nonprim.append((("dup" if r.is_duplicate else "supp" if r.is_supplementary else "sec"), base))
    # also: overlap-fragment pairing check -> count distinct mates
    starts = []
    for r in af.fetch("chr8", pos0, pos0+1):
        if not r.is_unmapped and r.reference_start <= pos0 < r.reference_end:
            starts.append((r.reference_start, r.is_reverse))
    print(label, "nonprimary_base_at_site:", nonprim, "n_covering:", len(starts))
    af.close()
