import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import statistics as st

CHROM, POS0, REF, ALT = "chr4", 46701463 - 1, "C", "T"

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    ref_nm, alt_nm = [], []
    cycle_alt, cycle_ref = [], []
    for col in bam.pileup(CHROM, POS0 - 30, POS0 + 30, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        pass
    # simpler: single-column approach like the main extractor, plus NM & cycle for ref vs alt
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qp].upper()
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = a.query_length or len(a.query_sequence)
            cycle = min(qp, qlen - 1 - qp)
            if base == ALT and not (a.is_secondary or a.is_supplementary or a.is_duplicate):
                alt_nm.append(nm); cycle_alt.append(cycle)
            elif base == REF and not (a.is_secondary or a.is_supplementary or a.is_duplicate):
                ref_nm.append(nm); cycle_ref.append(cycle)
    bam.close()
    print(f"{tag}: alt NM n={len(alt_nm)} {sorted(alt_nm)}  ref NM mean={st.mean([x for x in ref_nm if x is not None]):.2f} "
          f"med={st.median(ref_nm)} max={max(ref_nm)}  ref_frac_nm_ge2={(sum(1 for x in ref_nm if x>=2)/len(ref_nm)):.3f}")
    print(f"   ref cycle mean={st.mean(cycle_ref):.1f} alt cycle mean={st.mean(cycle_alt):.1f} alt cycles={sorted(cycle_alt)}")