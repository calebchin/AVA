"""Follow-up: inspect the -35 T mismatch cluster among VAR0273 alt reads."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr22"; POS0 = 23237703 - 1; ALT = "A"; CLUSTER_POS0 = POS0 - 35

def md_entries(aln):
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    if md is None: return None, []
    import re
    subs = []; ins = []; dels = []
    rp = aln.reference_start; i = 0
    cig = aln.cigartuples
    # use cigar to walk insertions too
    cigar = "x"
    # simpler: parse MD only; print full MD string for inspection
    return md, []

def main():
    bt = bam_access.open_tumor()
    alt_rows = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            if aln.query_sequence[qpos].upper() != ALT: continue
            qseq = aln.query_sequence
            qlen = aln.query_length or len(qseq)
            qp_cand = qpos
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            bq_cand = aln.query_qualities[qpos] if aln.query_qualities else None
            # base + BQ at the cluster position, if on this read
            cl = None
            for pair in aln.get_aligned_pairs():
                rp, qp = pair
                if rp == CLUSTER_POS0 and qp is not None:
                    cl = (qseq[qp].upper(),
                          aln.query_qualities[qp] if aln.query_qualities else None,
                          qp, len(qseq) - 1 - qp)
            alt_rows.append(dict(rev=aln.is_reverse, cand_dist=min(qp_cand, qlen-1-qp_cand),
                                 md=md, cluster=cl, start=aln.reference_start,
                                 qlen=qlen, nm=aln.get_tag("NM")))
    for r in sorted(alt_rows, key=lambda d: d["start"]):
        cl = r["cluster"]
        cltxt = ("cluster(bp=%s,BQ=%s,distToReadEnds=%s/%s)" % cl) if cl else "cluster_pos_off_read"
        print(f"start={r['start']} rev={r['rev']} candEndDist={r['cand_dist']} qlen={r['qlen']} "
              f"NM={r['nm']} MD={r['md']} {cltxt}")

    # pileup at cluster position: who has T there?
    cl_counts = collections.Counter(); cl_rev = collections.Counter()
    bq_cl = []
    for col in bt.pileup(CHROM, CLUSTER_POS0, CLUSTER_POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != CLUSTER_POS0: continue
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            b = aln.query_sequence[qpos].upper()
            cl_counts[b] += 1; cl_rev[(b, aln.is_reverse)] += 1
            if b == "T" and aln.query_qualities:
                bq_cl.append((aln.query_qualities[qpos], aln.is_reverse,
                              aln.query_name in {r0["qname"] for r0 in []}))
    print("\npileup at cluster pos (0-based %d / 1-based %d):" % (CLUSTER_POS0, CLUSTER_POS0+1))
    print(" base counts:", dict(cl_counts))
    print(" base/strand:", dict(cl_rev))
    print(" T-read BQs:", sorted(bq_cl, reverse=True))
    bt.close()

if __name__ == "__main__":
    main()