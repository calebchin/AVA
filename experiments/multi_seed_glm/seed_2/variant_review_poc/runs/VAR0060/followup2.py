import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr15", 37614558-1, "T", "A"
LO, HI = POS0-15, POS0+15

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    # pass 1: consensus
    counts = collections.defaultdict(collections.Counter)
    per_read = {}
    for aln in bam.fetch(CHROM, LO, HI+1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.query_sequence is None:
            continue
        obs = []
        for qpos, refp in aln.get_aligned_pairs(matches_only=True):
            if LO <= refp <= HI:
                b = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
                counts[refp][b] += 1
                obs.append((refp, b, bq))
        per_read[(aln.query_name, aln.reference_start, aln.is_reverse)] = dict(
            rev=aln.is_reverse, mapq=int(aln.mapping_quality), len=aln.query_length,
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None, obs=obs,
            cig=aln.cigartuples)
    cons = {p: c.most_common(1)[0][0] for p, c in counts.items()}
    print(f"=== {tag} === consensus: {''.join(cons[p] for p in sorted(cons))}")
    alt_reads = []
    deviating = []
    for (name, start, rev), r in per_read.items():
        devs = [(p+1, b, bq) for p, b, bq in r["obs"] if b != cons.get(p)]
        alt_here = any(p == POS0 and b == ALT for p, b, bq in r["obs"])
        if alt_here:
            alt_reads.append((name, start, rev, r, devs))
        elif devs:
            deviating.append((name, start, rev, r, devs))
    print(f"ALT reads: {len(alt_reads)}")
    for name, start, rev, r, devs in alt_reads:
        print(f"  {name} rev={rev} start={start} len={r['len']} mapq={r['mapq']} NM={r['nm']} qpos_of_site={[q_pos for q_pos, (p, b, bq) in zip([None]*9, [])] }")
        print(f"    site base +BQ: {[(p+1,b,bq) for p,b,bq in r['obs'] if p==POS0]}")
        print(f"    OTHER deviations in window: {[(p, b, bq) for p, b, bq in devs if p != POS0+1]}")
        print(f"    cigar: {r['cig']}")
        qpos_site = None
        # find qpos of site
        print(f"    pos_in_read(end_dist): site_refpos={POS0} start={start} -> approx dist from left=[{POS0-start}], right=[{start + r['len'] - POS0 - 1}] (indel-adjusted unknown)")
    print(f"Reads with OTHER deviations only (not at site): {len(deviating)}")
    for name, start, rev, r, devs in deviating[:20]:
        print(f"  {name} rev={rev} start={start} mapq={r['mapq']} NM={r['nm']} devs={devs}")
    if len(deviating) > 20:
        print(f"  ... and {len(deviating)-20} more")
    bam.close()
