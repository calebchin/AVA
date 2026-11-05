"""VAR0021 extra derived features. Reads ONLY alignment files via shared bam_access helper."""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 3563112, "T", "A"
POS0 = POS1 - 1
FLANK = 60

def local_view(bam, tag):
    # regional mismatch profile over +/-FLANK window: per-position non-ref base counts by read
    out = {"tag": tag, "mismatch_profile": {}, "alt_read_ids": [], "other_bases_normal": []}
    window = bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    count = {}
    for col in window:
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities else 0
            if base != REF and rp != POS0:
                count.setdefault(rp, {}).setdefault(base, []).append(int(bq))
        if rp == POS0:
            for pr in col.pileups:
                aln = pr.alignment
                qpos = pr.query_position
                if qpos is not None and aln.query_sequence is not None:
                    b = aln.query_sequence[qpos].upper()
                    if b not in (REF, ALT) and not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate):
                        out["other_bases_normal"].append(
                            dict(base=b, bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                                 mapq=int(aln.mapping_quality), qpos=qpos,
                                 name=aln.query_name, rev=bool(aln.is_reverse),
                                 ref_start=int(aln.reference_start), mate_rev=bool(aln.mate_is_reverse),
                                 tid=aln.template_id if hasattr(aln, "template_id") else None))
    # keep positions with >=2 alt-ish mismatches only, plus our locus
    prof = {}
    for rp, bases in sorted(count.items()):
        for b, bqs in bases.items():
            prof.setdefault(rp, {})[b] = {"n": len(bqs), "bq": sorted(bqs)}
    out["mismatch_profile"] = {str(k - POS0): v for k, v in prof.items()}
    return out

def alt_read_detail(bam, tag):
    details = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != ALT:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            # count mismatches vs reference if we can fetch reference? NM tag instead
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            details.append(dict(
                name=aln.query_name, tag=tag, qpos=qpos, qlen=qlen, rel=int(qpos),
                fwd=not aln.is_reverse, mapq=int(aln.mapping_quality),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                nm=nm, ref_start=int(aln.reference_start), end_dist=min(qpos, qlen - 1 - qpos),
                mate_start=aln.next_reference_start, mate_rev=bool(aln.mate_is_reverse),
                cigartuples=aln.cigartuples))
    return details

report = {}
bt = bam_access.open_tumor()
report["tumor_alt_detail"] = alt_read_detail(bt, "tumor")
tt = local_view(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
report["normal_alt_detail"] = alt_read_detail(bn, "normal")
nt = local_view(bn, "normal")
bn.close()
report["tumor_window"] = tt
report["normal_window"] = nt
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0021/extra_features.json", "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps({k: (v if k.endswith("detail") or k.endswith("bases") else {kk: vv for kk, vv in list(v["mismatch_profile"].items())[:20]}) for k, v in report.items() if isinstance(v, dict)}, indent=2))