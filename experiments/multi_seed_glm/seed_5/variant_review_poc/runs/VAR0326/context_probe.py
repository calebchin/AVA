"""Custom read-level context probe for VAR0326 chr7:115563236 C>T.

Written by the adjudicating agent; modifies nothing shared. Adds:
- identity/cigar/mate of the alt-supporting read(s)
- all per-read mismatches of that read vs its aligned pair-read (via NM tag not enough)
- pileup of surrounding window (-/+ 60bp) to find nearby mismatches/indels that could
  cause misalignment-driven false calls at this position
- fragment-level check: mate of alt read, its base at the locus, mate MQ
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 115563236, "C", "T"
P0 = POS - 1  # 0-based

out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    rec = {"mismatches_per_alt_read": [], "window_other_var_signal": {}, "indels_near": {}}
    # window pileup: count non-ref-ish signal per position using consensus from reads
    window = 60
    per_pos = {}  # pos0 -> Counter of bases, plus indel counters
    for pcol in bam.pileup(CHROM, P0 - window, P0 + window + 1, truncate=True,
                           stepper="nofilter", max_depth=5000):
        p = pcol.reference_pos
        if p < P0 - window or p > P0 + window:
            continue
        bases = collections.Counter()
        indels = collections.Counter()
        for pr in pcol.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.mapping_quality < 1:
                continue
            if pr.is_del or pr.is_refskip:
                bases["-"] += 1
            else:
                bases[aln.query_sequence[pr.query_position]] += 1
            if pr.indel != 0:
                indels[(pr.indel, aln.cigarstring[:20])] += 1
        per_pos[p] = (bases, indels)
    # alt-support reads detail
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        b = r.query_sequence[P0 - r.reference_start] if P0 >= r.reference_start and (P0 - r.reference_start) < len(r.query_sequence) else None
        if b == ALT:
            qpos = P0 - r.reference_start
            rec["mismatches_per_alt_read"].append({
                "name": r.query_name,
                "flag": r.flag,
                "mapq": r.mapping_quality,
                "cigar": r.cigarstring,
                "start": r.reference_start + 1,
                "end": r.reference_end,
                "read_len": r.infer_read_length(),
                "qpos": qpos,
                "dist_to_left_end": qpos,
                "dist_to_right_end": len(r.query_sequence) - qpos - 1,
                "NM": r.get_tag("NM") if r.has_tag("NM") else None,
                "mate_start": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
                "mate_chr": bam.get_reference_name(r.next_reference_id) if r.next_reference_id >= 0 else None,
                "tlen": r.template_length,
                "seq_around": r.query_sequence[max(0, qpos-10):qpos+11],
            })
            # base qualities flanking
            rec.setdefault("altread_bq_window", r.query_qualities[max(0,qpos-10):qpos+11].tolist())
            # mate base at this locus
            mate = None
            try:
                for m in bam.fetch(CHROM, P0, P0 + 1):
                    if m.query_name == r.query_name and m.is_read1 != r.is_read1:
                        mp = P0 - m.reference_start
                        if 0 <= mp < len(m.query_sequence):
                            mate = {"base_at_locus": m.query_sequence[mp], "mapq": m.mapping_quality,
                                    "start": m.reference_start + 1, "cigar": m.cigarstring}
            except Exception as e:
                mate = {"error": str(e)}
            rec["mate_of_alt_read"] = mate
        else:
            rec["mismatches_per_alt_read"].append({"name": r.query_name, "note": "ref-support read seen in fetch?"})
    # summarize window: positions where a minority base (not consensus C/G/A/T majority) sits,
    # i.e., local heterogeneity that could seed misalignment
    het = []
    for p, (bases, indels) in sorted(per_pos.items()):
        tot = sum(v for k, v in bases.items() if k != "-")
        if tot == 0:
            continue
        maj, mc = bases.most_common(1)[0]
        minor = tot - mc
        if p == P0:
            continue
        if minor >= 2 and minor / tot >= 0.05:
            het.append({"pos1": p + 1, "offset_from_variant": p - P0,
                        "major": f"{maj}:{mc}", "n_minor": minor, "total": tot,
                        "minor_detail": {k: v for k, v in bases.items() if v != mc and k != "-"}})
        if indels:
            rec["indels_near"][str(p + 1)] = dict(indels)
    rec["nearby_minority_positions_count"] = len(het)
    rec["nearby_minority_top"] = sorted(het, key=lambda d: -d["n_minor"])[:10]
    # base at locus, distribution again for sanity
    rec["locus_bases"] = dict(per_pos.get(P0, ({}, {}))[0])
    out[name] = rec

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0326/context_probe.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))