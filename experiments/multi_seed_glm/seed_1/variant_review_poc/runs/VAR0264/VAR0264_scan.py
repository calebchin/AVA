"""Custom extra view for VAR0264 (chr12:53949 G>A).

1) Neighborhood scan chr12:53874-54024: per-position pileup base composition in
   tumor and normal (MAPQ>=20, BQ>=20, primary reads only) to detect a local
   artifact stripe (clustered low-VAF mismatches).
2) Read-position-in-cycle distribution of the 12 alt bases in tumor
   (distance from both read ends and forward-offset fraction).
3) Alt-read mate-check: are alt-read mates also landing here (overlapping
   fragments double-counting the same molecule)?
"""
import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 53949
LO, HI = 53874, 54024  # 1-based inclusive

def scan(bam):
    comp = defaultdict(Counter)
    for col in bam.pileup(CHROM, LO - 1, HI, truncate=False, min_base_quality=0,
                          stepper="nofilter", max_depth=10000):
        p = col.reference_pos + 1
        if not (LO <= p <= HI):
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            a = r.alignment
            if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            if a.mapping_quality < 20:
                continue
            q = a.query_qualities[r.query_position] if a.query_qualities is not None else 0
            if q < 20:
                continue
            comp[p][a.query_sequence[r.query_position]] += 1
    return comp

tcomp = scan(open_tumor())
ncomp = scan(open_normal())

# consensus "ref" base per position = majority of NORMAL (matched normal defines ref here)
suspects = []
for p in range(LO, HI + 1):
    nt, nn = tcomp.get(p, Counter()), ncomp.get(p, Counter())
    depth_n = sum(nn.values())
    depth_t = sum(nt.values())
    if depth_t < 20 or depth_n < 20:
        continue
    cons = nn.most_common(1)[0][0]
    alt_reads = sum(v for b, v in nt.items() if b != cons)
    noncons_n = sum(v for b, v in nn.items() if b != cons)
    if alt_reads >= 3 and alt_reads / depth_t < 0.30 and noncons_n == 0:
        suspects.append({"pos": p,
                         "consensus_ref": cons,
                         "tumor_alt_reads": alt_reads, "tumor_depth": depth_t,
                         "tumor_alt_composition": {b: v for b, v in nt.items() if b != cons},
                         "normal_noncons": noncons_n, "normal_depth": depth_n})

out = {"window": [LO, HI], "suspect_lowvaf_positions_tumor_only": suspects}

# per-read alt detail at focal site, tumor: end distances + fragment/mates
fwd_offsets, alt_reads = [], []
for col in open_tumor().pileup(CHROM, POS - 1, POS, truncate=False, min_base_quality=0,
                               stepper="nofilter", max_depth=10000):
    if col.reference_pos + 1 != POS:
        continue
    for r in col.pileups:
        if r.is_del or r.is_refskip:
            continue
        a = r.alignment
        if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary:
            continue
        if a.mapping_quality < 20:
            continue
        q = a.query_qualities[r.query_position]
        if a.query_sequence[r.query_position] != "A":
            continue
        L = a.query_length
        fpos = r.query_position  # 0-based offset in read as stored (reverse-complement of forward)
        fwd_offsets.append(fpos / L)
        mate = a.get_tag("MQ") if a.has_tag("MQ") else None
        alt_reads.append({"name": a.query_name, "qstart": a.query_alignment_start + 1,
                          "qend": a.query_alignment_end, "readlen": L,
                          "fwd_frac": round(fpos / L, 3), "cycle_decile": round(fpos / L, 2),
                          "mq_mate": mate, "mate_pos": a.next_reference_start + 1 if a.next_reference_start >= 0 else None})

import statistics as st
out["tumor_alt_read_positions"] = alt_reads
out["tumor_alt_fwd_frac_median"] = st.median(fwd_offsets)
out["tumor_alt_fwd_frac_quartiles"] = [st.quantiles(fwd_offsets, n=4)] if len(fwd_offsets) > 3 else None
out["tumor_alt_distinct_qstarts"] = len({r["qstart"] for r in alt_reads})
out["tumor_alt_distinct_mate_positions"] = len({r["mate_pos"] for r in alt_reads if r["mate_pos"]})

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0264/extra_features.json", "w") as f:
    json.dump(out, f, indent=1)

print(json.dumps(out["suspect_lowvaf_positions_tumor_only"], indent=1))
print("n_alt_reads:", len(alt_reads))
print("alt fwd_frac median:", out["tumor_alt_fwd_frac_median"])
print("alt distinct query-alignment starts:", out["tumor_alt_distinct_qstarts"])
print("alt distinct mate positions:", out["tumor_alt_distinct_mate_positions"])
for r in alt_reads:
    print(r)