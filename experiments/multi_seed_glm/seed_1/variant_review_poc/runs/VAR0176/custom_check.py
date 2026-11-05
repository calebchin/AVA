"""VAR0176 extended checks (FIXED 0-based coords):
- pileup at locus 1-based 3410974 (0-based 3410973) and neighbors +/-5
- co-occurrence of alt at neighbor 1-based 3410973 (0-based 3410972)
- per-alt-read second mismatch and same-template structure
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM = "chr4"
LOC = 3410974          # 1-based
LOC0 = LOC - 1         # 0-based = 3410973
NB0 = LOC0 - 1         # 0-based 3410972, 1-based 3410973
W = 200

def pileup_tables(bam, sample):
    cnt = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, LOC0 - W, LOC0 + W + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_end is None:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            cnt[rp][r.query_sequence[qp].upper()] += 1
    print(f"=== {sample} pileup (1-based ref pos: counts) ===")
    for p in range(LOC0 - 6, LOC0 + 7):
        print(f"  {p + 1}: {dict(cnt[p].most_common())}")

def locus_analysis(bam, sample):
    n_t = n_c = 0
    both = c_only = t_nb_c_loc = 0
    tpl = {}
    alt_details = []
    for r in bam.fetch(CHROM, LOC0 - W, LOC0 + W + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_end is None:
            continue
        d = dict(r.get_aligned_pairs(matches_only=True))
        # 0-based mapping: rp -> qp
        inv = collections.defaultdict(list)
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is not None and qp is not None:
                inv[rp].append(qp)
        def base_at(rp):
            qps = inv.get(rp)
            if not qps:
                return None
            qp = qps[0]
            return r.query_sequence[qp], int(r.query_qualities[qp])
        nb = base_at(NB0)
        lc = base_at(LOC0)
        if nb is None or lc is None:
            continue
        nb_b, nb_q = nb
        lc_b, lc_q = lc
        if nb_b == "T" and nb_q >= 20:
            n_t += 1
            if lc_b == "T":
                both += 1
                tpl[r.query_name] = (r.query_name, r.reference_start, r.next_reference_start,
                                     r.template_length, "+" if r.is_forward else "-",
                                     lc_q, nb_q, r.mapping_quality)
                alt_details.append(r)
            else:
                t_nb_c_loc += 1
        elif lc_b == "C" and nb_b == "C":
            n_c += 1
            c_only += 1
    print(f"=== {sample} haplotype at (1-based 3410973 nb, 3410974 locus) ===")
    print(f"  reads with solid(nb=T) total: {n_t}; nb=T & locus=T: {both}; nb=T & locus=C: {t_nb_c_loc}; nb=C & locus=C: {c_only}")
    print("  alt (nb=T&locus=T) reads: name, start, mate_start, TLEN, strand, BQ_loc, BQ_nb, MQ")
    for v in tpl.values():
        print("   ", v)

bt = bam_access.open_tumor()
pileup_tables(bt, "TUMOR")
locus_analysis(bt, "TUMOR")
bn = bam_access.open_normal()
pileup_tables(bn, "NORMAL")
locus_analysis(bn, "NORMAL")