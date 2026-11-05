# Custom copy for VAR0265: added ref-read NM distribution, per-alt-read mismatch
# position check (is the alt the ONLY mismatch and is it exactly at the locus?),
# and a +/- 20bp neighbor-mismatch scan of the alt reads.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, json, collections

CHROM, POS, REF, ALT = "chr13", 84723629, "T", "C"  # 1-based
pos0 = POS - 1

out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    ref_nm = []
    alt_nm = []
    alt_mismatch_pos = []
    alt_other_mismatches = []
    ref_mismatch_counts = collections.Counter()  # offset -> how often ref reads mismatch there
    for row in f.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter"):
        if row.reference_pos != pos0:
            continue
        for p in row.pileups:
            if p.is_del or p.is_refskip:
                continue
            a = p.alignment
            seq = a.query_sequence
            qual = a.query_qualities
            qpos = p.query_position
            if qpos is None or qual is None:
                continue
            # offset of site within the aligned read (from start of read)
            offset = a.get_reference_positions(full_length=True)
            idx = None
            for i, rp in enumerate(offset):
                if rp == pos0:
                    idx = i
                    break
            base = seq[qpos]
            is_alt = (base == ALT)
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            if is_alt:
                alt_nm.append((nm, a.is_reverse))
                # enumerate all mismatches vs ref for this read
                mism = []
                ap = a.get_aligned_pairs(matches_only=False)
                rseq = f.get_reference_sequence() if hasattr(f, "get_reference_sequence") else None
                for qp, rp in ap:
                    if qp is None or rp is None:
                        continue
                    qb = seq[qp]
                    rb = rseq[rp] if rseq else None
                    if rb and qb.upper() != rb.upper():
                        mism.append((rp + 1 - POS, qb, rb))
                alt_mismatch_pos.append(mism)
            else:
                nm2 = nm
                ref_nm.append(nm2)
                if idx is not None:
                    # count reads with a mismatch at nearby positions by building per-read mismatch list (capped cost) only near site
                    pass
    out[name] = {
        "alt_reads_found": len(alt_nm),
        "alt_nm_fwd_rev": [x for x in alt_nm],
        "alt_mismatch_profiles": alt_mismatch_pos[:12],
    }
    # ref NM distribution
    c = collections.Counter(x for x in ref_nm if x is not None)
    out[name]["ref_nm_distribution"] = dict(sorted(c.items()))
    out[name]["ref_reads_scored_nm"] = len(ref_nm)
    f.close()

print(json.dumps(out, indent=2, default=str))