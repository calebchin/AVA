import json, os, sys, math
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1

def fetch_spanning(bam):
    """All reads overlapping the locus, with per-read detail."""
    out = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        pos_in_ref = aln.reference_start
        base_at = {}
        qpos_at_locus = None
        for qp, rp in aln.get_aligned_pairs(matches_only=False):
            if rp == POS0 and qp is not None:
                qpos_at_locus = qp
        if qpos_at_locus is None:
            continue
        b = aln.query_sequence[qpos_at_locus].upper()
        bq = int(aln.query_qualities[qpos_at_locus]) if aln.query_qualities is not None else None
        qlen = aln.query_length or len(aln.query_sequence)
        # mismatch map over the read: positions where read base != consensus-ish -> we just record
        # the read's own bases at +/-12 ref positions around the locus
        neigh = {}
        off = -12
        # build ref-position -> read-position map
        rp2qp = {}
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            rp2qp[rp] = qp
        for o in range(-12, 13):
            rp = POS0 + o
            if rp in rp2qp:
                qp = rp2qp[rp]
                neigh[o] = aln.query_sequence[qp].upper()
            else:
                neigh[o] = None
        try: nm = int(aln.get_tag("NM"))
        except KeyError: nm = None
        out.append(dict(
            name=aln.query_name, strand=("-" if aln.is_reverse else "+"),
            base=b, bq=bq, mapq=int(aln.mapping_quality),
            read_len=qlen, qpos=qpos_at_locus,
            dist_left=qpos_at_locus, dist_right=qlen - 1 - qpos_at_locus,
            ref_start=int(aln.reference_start), nm=nm,
            cigar=aln.cigarstring if aln.cigarstring else None,
            neigh=neigh,
            mate_ref=aln.next_reference_start if aln.next_reference_start is not None else None,
            is_read1=aln.is_read1, is_read2=aln.is_read2,
            proper=aln.is_proper_pair,
        ))
    return out

def main():
    bt = bam_access.open_tumor()
    t = fetch_spanning(bt)
    # also look for mates of alt reads elsewhere
    alts = [r for r in t if r["base"] == ALT]
    mate_b = {}
    for a in alts:
        mate_b[a["name"]] = None
        seg = bt.mate(a and pysam.AlignedSegment()) if False else None
    refreads = [r for r in t if r["base"] == REF]
    bt.close()

    # mate check via name lookup over a window around mate positions
    bt = bam_access.open_tumor()
    for a in alts:
        try:
            for aln in bt.fetch(CHROM, max(0, a["mate_ref"] - 2), a["mate_ref"] + 2):
                if aln.query_name == a["name"] and aln.is_secondary is False:
                    qp = None
                    for q, r in aln.get_aligned_pairs(matches_only=True):
                        if r == POS0:
                            qp = q
                    if qp is not None and aln.query_sequence:
                        mate_b[a["name"]] = dict(
                            strand=("-" if aln.is_reverse else "+"),
                            base=aln.query_sequence[qp].upper(),
                            bq=(int(aln.query_qualities[qp]) if aln.query_qualities else None),
                            mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start))
                    else:
                        mate_b[a["name"]] = dict(strand=("-" if aln.is_reverse else "+"),
                                                 base="NOT_SPANNING", ref_start=int(aln.reference_start))
                    break
        except (ValueError, KeyError):
            mate_b[a["name"]] = "unmapped_mate"
    # same for normal
    bn = bam_access.open_normal()
    n = fetch_spanning(bn)
    bn.close()

    # neighbor consensus from ref reads (tumor), then count mismatches per alt read vs consensus
    consensus = {}
    for o in range(-12, 13):
        c = Counter((r["neigh"][o] or "-") for r in refreads)
        base, cnt = c.most_common(1)[0]
        consensus[o] = base if (cnt >= 0.8 * len(refreads) and base != "-") else None
    alt_mm = []
    for r in alts:
        mm = [o for o in range(-12, 13) if consensus[o] and r["neigh"][o] and r["neigh"][o] != consensus[o] and o != 0]
        alt_mm.append(dict(name=r["name"], strand=r["strand"], mismatches=mm,
                           shared_with_other_alts=None))
    # do alt reads share mismatch positions with each other?
    shared = alt_mm
    for i, a in enumerate(shared):
        others = [set(x["mismatches"]) for j, x in enumerate(shared) if j != i]
        a["shared_with_other_alts"] = sorted(sorted(set(a["mismatches"]) & o) for o in others)[0]

    ref_nm = sorted(r["nm"] for r in refreads)
    report = dict(
        tumor_total_spanning=len(t), alt_reads=len(alts),
        alt_read_detail=alts, mate_bases=mate_b,
        ref_nm_dist=Counter(ref_nm), ref_nm_median=None,
        consensus_window_minus12_plus12=consensus,
        alt_mismatch_profile_vs_refconsensus=alt_mm,
        normal_total_spanning=len(n),
        normal_alt=len([r for r in n if r["base"] == ALT]),
        normal_fwd_rev_alt=None,
    )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0105/ext_features.json", "w") as fh:
        json.dump(report, fh, indent=2)
    # human summary
    print("ALT read detail (tumor):")
    for a in alts:
        print(f"  {a['name']} strand={a['strand']} base={a['base']} bq={a['bq']} mq={a['mapq']} "
              f"readlen={a['read_len']} qpos={a['qpos']} distL={a['dist_left']} distR={a['dist_right']} "
              f"start={a['ref_start']} nm={a['nm']} cigar={a['cigar']} read1={a['is_read1']}")
    print("mate bases at locus:", mate_b)
    print("ref NM dist:", dict(Counter(ref_nm)))
    print("consensus window:", consensus)
    print("alt mismatch profile:", [(m['name'], m['strand'], m['mismatches'], m['shared_with_other_alts']) for m in alt_mm])
    print("normal spanning:", len(n), "alt:", report["normal_alt"])
    fwd = sum(1 for r in n if r["base"] == ALT and r["strand"] == "+")
    print("normal alt fwd/rev:", fwd, report["normal_alt"] - fwd)

if __name__ == "__main__":
    main()
