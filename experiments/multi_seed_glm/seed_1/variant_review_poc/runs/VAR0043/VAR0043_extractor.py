"""Custom context features for VAR0043 chr12:13849848 C>G.
Derived from the shared extractor; adds:
 - NM / mismatch profile of REF reads at the site
 - mismatches on ALT reads elsewhere in the read (context quality)
 - alt allele counts in a +/-25bp neighborhood (neighboring-variant context)
 - per-position alt counts in window (stacking check)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 13849848, "C", "G"
POS0 = POS - 1

def scan(handle, name):
    pileup = collections.Counter()
    per_pos_alt = collections.Counter()
    ref_read_nm = []
    alt_read_nm_extra = []   # mismatches other than the variant itself
    alts_at_other_positions = collections.Counter()
    for pcol in handle.pileup(CHROM, POS0 - 25, POS0 + 25, truncate=False,
                              stepper="nofilter", min_base_quality=0,
                              max_depth=100000):
        if not (POS0 - 25 <= pcol.reference_pos <= POS0 + 25):
            continue
        for read in pcol.pileups:
            if read.is_refskip:
                continue
            qpos = read.query_position
            base = read.alignment.query_sequence[qpos] if qpos is not None else "*"
            pileup[(pcol.reference_pos, base)] += 1
            if pcol.reference_pos == POS0:
                if base == ALT and not read.alignment.is_duplicate:
                    pass
                if base == REF:
                    ref_read_nm.append(read.alignment.get_tag("NM") if read.alignment.has_tag("NM") else None)
    return pileup, ref_read_nm

def detailed(handle, name):
    out = {"name": name}
    ref_nm, alt_nm, alt_other_mismatch_offsets = [], [], []
    window_alt = collections.Counter()   # alt alleles at other positions within +/-25
    ref_at_site = 0
    for pcol in handle.pileup(CHROM, POS0 - 25, POS0 + 25, truncate=False,
                              stepper="nofilter", min_base_quality=0,
                              max_depth=100000):
        rp = pcol.reference_pos
        for read in pcol.pileups:
            if read.is_refskip or read.query_position is None:
                continue
            qpos = read.query_position
            base = read.alignment.query_sequence[qpos]
            aln = read.alignment
            if rp == POS0:
                if base == REF:
                    ref_at_site += 1
                    ref_nm.append(aln.get_tag("NM") if aln.has_tag("NM") else None)
                elif base == ALT:
                    alt_nm.append(aln.get_tag("NM") if aln.has_tag("NM") else None)
                    # count other mismatches vs reference within the aligned part
                    seq = aln.query_sequence
                    qual = aln.query_qualities
                    # walk aligned pairs to find mismatches at offsets relative to variant
                    for (r_aln, q_aln, l) in aln.get_aligned_pairs(with_seq=True, matches_only=False):
                        if r_aln is None or q_aln is None or l is None:
                            continue
                        if r_aln != POS0 and q_aln < len(seq) and seq[q_aln].upper() != l.upper():
                            alt_other_mismatch_offsets.append(q_aln - qpos)
                        if abs(r_aln - POS0) <= 25 and r_aln != POS0:
                            window_alt[(r_aln, aln.query_sequence[q_aln].upper())] += 1
    out["ref_read_nm_hist"] = dict(collections.Counter(ref_nm))
    out["alt_read_nm_hist"] = dict(collections.Counter(alt_nm))
    out["n_alt_other_mismatches"] = len(alt_other_mismatch_offsets)
    out["alt_other_mismatch_offsets_hist"] = dict(collections.Counter(alt_other_mismatch_offsets))
    # window alt alleles: exclude low-count noise; report top
    out["window_alt_positions_top"] = sorted(
        ((f"{p+1}{b}", c) for (p, b), c in window_alt.items() if c >= 5),
        key=lambda x: -x[1])[:10]
    return out

def main():
    res = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        with opener() as hf:
            res[name] = detailed(hf, name)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0043/context_features.json", "w") as f:
        json.dump(res, f, indent=2, default=str)
    print(json.dumps(res, indent=2, default=str))

main()