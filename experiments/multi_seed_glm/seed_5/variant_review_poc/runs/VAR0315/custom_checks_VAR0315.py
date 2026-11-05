#!/usr/bin/env python
"""VAR0315 custom read-level checks (my copy; supplements the shared extractor).

Adds:
1. Background mismatch profile: NM distribution of REF reads at the locus (tumor
   and normal) so alt-read NM can be judged against the regional baseline.
2. Neighbor scan: +/-40 bp window pileup in tumor and normal, flagging any other
   position with >=3 reads showing a non-reference base fraction >=0.10
   (detects misalignment hotspots / adjacent-variant clusters).
3. Alt-read MQ per strand and fragment-start overlap for ref vs alt (orientation-pair pattern).
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr19", 21712231
POS0 = POS - 1
REF, ALT = "G", "A"
WIN = 40
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0315/custom_checks_VAR0315.json"

def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

def locus_ref_read_profile(bam):
    res = {}
    alt_nms, ref_nms, alt_mq_f, alt_mq_r = [], [], [], []
    starts_alt, starts_ref = set(), set()
    done = False
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if done:
            break
        if col.reference_pos != POS0:
            continue
        done = True
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            nm = nm_of(aln)
            base = aln.query_sequence[qpos].upper()
            if base == REF:
                if nm is not None:
                    ref_nms.append(nm)
                starts_ref.add(int(aln.reference_start))
            elif base == ALT:
                if nm is not None:
                    alt_nms.append(nm)
                (alt_mq_f if not aln.is_reverse else alt_mq_r).append(int(aln.mapping_quality))
                starts_alt.add(int(aln.reference_start))
    res = dict(ref_nm=dict(n=len(ref_nms),
                            mean=round(st.mean(ref_nms), 3) if ref_nms else None,
                            median=st.median(ref_nms) if ref_nms else None,
                            frac_nm_ge1=round(sum(1 for x in ref_nms if x >= 1) / len(ref_nms), 3) if ref_nms else None),
                alt_nm=dict(n=len(alt_nms),
                            mean=round(st.mean(alt_nms), 3) if alt_nms else None,
                            median=st.median(alt_nms) if alt_nms else None,
                            frac_nm_ge1=round(sum(1 for x in alt_nms if x >= 1) / len(alt_nms), 3) if alt_nms else None),
                alt_mapq_fwd_median=st.median(alt_mq_f) if alt_mq_f else None,
                alt_mapq_rev_median=st.median(alt_mq_r) if alt_mq_r else None,
                alt_frag_starts_alone=len(starts_alt - starts_ref),
                ref_frag_starts=len(starts_ref))
    return res

def neighbor_scan(bam):
    """Per-position non-ref fraction across +/-40bp, thresholded at >=10%."""
    flags = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos + 1
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
        n_del_skip = 0
        total = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            total += 1
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                n_del_skip += 1
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
        if p == POS or total < 5:
            continue
        # non-reference fraction excludes whatever the consensus(ref) allele is
        top = max(counts, key=lambda k: counts[k])
        alt_tot = sum(v for k, v in counts.items() if k != top)
        frac = alt_tot / max(total - n_del_skip, 1)
        if frac >= 0.10 and total - n_del_skip >= 3:
            flags[p] = dict(depth=total, nondel=total - n_del_skip, top=top,
                            counts=counts, nondenom=total - n_del_skip,
                            nonref_frac=round(frac, 3))
    return flags

def main():
    out = dict(variant_id="VAR0315", locus=f"{CHROM}:{POS}")
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        prof = locus_ref_read_profile(bam)
        scan = neighbor_scan(bam)
        bam.close()
        out[name] = dict(ref_read_profile=prof, neighbor_flags=scan,
                         n_neighbor_flags=len(scan))
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()