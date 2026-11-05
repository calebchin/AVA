"""Turn the raw extractor JSON into a compact, readable text block for the LLM prompt.

Lossless w.r.t. the extractor's numeric features (only boilerplate fields -- genome/coord
note, 'samples', 'note' -- are dropped); no verdict, label, or external information.
"""


def _num(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return f"{x:.4g}"
    return str(x)


def _stats(d):
    if not d or not d.get("n"):
        return "none (n=0)"
    return (f"n={d['n']} mean={_num(d['mean'])} median={_num(d['median'])} "
            f"min={_num(d['min'])} max={_num(d['max'])}")


def _sample(name, s):
    L = [f"{name}"]
    L.append(f"  depth: primary={s['primary_depth']} (all reads at site={s['total_reads_at_site']}); "
             f"ref={s['ref_count']} alt={s['alt_count']} other-base={s['other_base_count']} "
             f"del/skip={s['del_or_skip_count']}; VAF={_num(s['vaf_from_reads'])}")
    L.append(f"  strand (fwd/rev): alt={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
             f"ref={s['ref_strand_fwd']}/{s['ref_strand_rev']}; strand-bias Fisher p={_num(s['strand_bias_fisher_p'])}")
    L.append(f"  base quality: alt[{_stats(s['alt_baseq'])}] ref[{_stats(s['ref_baseq'])}]; "
             f"alt reads with BQ<20={s['alt_baseq_lt20']}")
    L.append(f"  mapping quality: alt[{_stats(s['alt_mapq'])}] ref[{_stats(s['ref_mapq'])}]; "
             f"alt MQ0={s['alt_mapq0_count']}, alt MQ<20={s['alt_mapq_lt20']}")
    L.append(f"  alt distance to nearest read end: [{_stats(s['alt_readend_dist'])}]; "
             f"within 5bp={s['alt_within_5bp_of_end']} (frac={_num(s['alt_frac_near_end'])}); "
             f"within 30bp={s['alt_within_30bp_of_end']} (frac={_num(s['alt_frac_near_end_30'])})")
    L.append(f"  alt mismatches NM: [{_stats(s['alt_nm'])}]")
    L.append(f"  alt soft-clip length: [{_stats(s['alt_softclip'])}]; soft-clipped alt reads={s['alt_softclipped_reads']}")
    L.append(f"  alt fragments: distinct start positions={s['alt_distinct_fragment_starts']} "
             f"(frac of alt reads={_num(s['alt_frac_distinct_starts'])}); proper-pair={s['alt_proper_pair']}; "
             f"duplicate={s['alt_duplicate_reads']}; secondary/supplementary={s['alt_secondary_or_supp_reads']}")
    t = s.get("alt_read_table") or []
    if t:
        L.append(f"  alt read table ({len(t)} reads; strand, BQ, MQ, dist-to-end, NM, softclip, ref_start):")
        for r in t:
            L.append(f"    strand={r['strand']} BQ={r['bq']} MQ={r['mapq']} end={r['end_dist']} "
                     f"NM={r['nm']} sc={r['softclip']} start={r['ref_start']}")
    else:
        L.append("  alt read table: none")
    return "\n".join(L)


def format_compact(d):
    sc = d["somatic_check"]
    parts = [
        f"Candidate: {d['variant_id']}  {d['locus']}  {d['ref']}>{d['alt']}  ({d['genome']}, {d['coord']})",
        f"(read-end thresholds used below: strict={d['end_near_bp']}bp, SOP={d['end_near_sop_bp']}bp)",
        "",
        _sample("TUMOR", d["tumor"]),
        "",
        _sample("NORMAL", d["normal"]),
        "",
        f"Somatic check: tumor VAF={_num(sc['tumor_vaf'])} (alt={sc['tumor_alt']}); "
        f"normal VAF={_num(sc['normal_vaf'])} (alt={sc['normal_alt']}, depth={sc['normal_depth']})",
    ]
    return "\n".join(parts) + "\n"
