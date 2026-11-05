#!/usr/bin/env python
"""VAR0076 custom views: compare alt-read NM vs ref-read NM at the same site,
inspect the other mismatches carried by the alt reads, and check mate coverage.
Reads only the alignment files via bam_access."""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 139487303, "C", "T"
POS0 = POS1 - 1

def collects(bam):
    out = {"ref": [], "alt": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if base == REF:
                out["ref"].append(aln)
            elif base == ALT:
                out["alt"].append(aln)
    return out

def mismatch_detail(bam, aln):
    """Non-ref-forward mismatches within +/-30bp of the site, forward-oriented."""
    ref_window = str(bam.fetch(CHROM, POS0 - 30, POS0 + 31)).upper()
    qs = str((aln.get_forward_sequence() or aln.query_sequence)).upper()
    detail = []
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None:
            continue
        if abs(rpos - POS0) > 30:
            continue
        rb = ref_window[rpos - (POS0 - 30)]
        qb = qs[qpos]
        if qb != rb:
            detail.append(dict(ref_pos=rpos + 1, ref=rb, read=qb,
                               is_site=(rpos == POS0),
                               is_alt=(rpos == POS0 and qb == ALT)))
    return detail

report = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    b = opener()
    c = collects(b)
    ref_nm = [int(a.get_tag("NM")) for a in c["ref"] if a.has_tag("NM")]
    alt_nm = [int(a.get_tag("NM")) for a in c["alt"] if a.has_tag("NM")]
    mat_info = []
    for a in c["alt"]:
        try:
            m = b.mate(a)
        except (ValueError, KeyError):
            m = None
        info = None
        if m is not None and not (m.is_secondary or m.is_supplementary or m.is_duplicate):
            cov_site = m.reference_start <= POS0 < (m.reference_end or m.reference_start)
            mseq = str(m.get_forward_sequence() or "").upper()
            mbase = None
            q = m.get_aligned_pairs(matches_only=True)
            for mq, mr in q:
                if mr == POS0 and mq is not None:
                    mbase = mseq[mq]
                    break
            info = dict(mate_covers_site=bool(cov_site),
                        mate_ref_start=m.reference_start + 1,
                        mate_base_at_site=mbase,
                        mate_mq=m.mapping_quality)
        mat_info.append(info)
    report[name] = {
        "n_ref": len(c["ref"]), "n_alt": len(c["alt"]),
        "ref_nm_median": st.median(ref_nm) if ref_nm else None,
        "ref_nm_mean": round(st.mean(ref_nm), 2) if ref_nm else None,
        "ref_nm_dist": {str(k): ref_nm.count(k) for k in sorted(set(ref_nm))},
        "alt_nm": alt_nm,
        "ref_reads_with_nm_ge4": sum(1 for n in ref_nm if n >= 4),
        "alt_read_details": [mismatch_detail(b, a) for a in c["alt"]],
        "alt_mates": mat_info,
    }
    b.close()

outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0076_extra.json")
with open(outpath, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))