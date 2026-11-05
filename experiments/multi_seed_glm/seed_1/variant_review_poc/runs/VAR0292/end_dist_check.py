"""Scratch: empirical end_dist (qpos) null distribution from ref reads vs alt reads,
per strand, plus read lengths, for VAR0292. Also count forward reads with qpos<=17."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr14", 105771432
POS0 = POS - 1

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            recs.append(dict(base=aln.query_sequence[qp].upper(),
                             rev=bool(aln.is_reverse),
                             qpos=qp, end_dist=min(qp, qlen - 1 - qp),
                             qlen=qlen, rs=int(aln.reference_start) + 1))
    bam.close()
    print("===", tag)
    print(" read length distribution:", sorted({r["qlen"] for r in recs}))
    for strand, sd in (("+", False), ("-", True)):
        f = [r for r in recs if r["rev"] == sd]
        ref = [r for r in f if r["base"] == "T"]
        alt = [r for r in f if r["base"] == "C"]
        print(f" strand {strand}: n={len(f)} ref={len(ref)} alt={len(alt)}")
        for grp, rows in (("ref", ref), ("alt", alt)):
            if not rows:
                continue
            ed = sorted(r["end_dist"] for r in rows)
            print(f"   {grp}: end_dist sorted={ed}")
            print(f"   {grp}: median={st.median(ed)} frac<=30={sum(1 for d in ed if d<=30)}/{len(ed)}")
        # null: what fraction of ALL reads of this strand have end_dist<=17 / <=30
        alled = [r["end_dist"] for r in f]
        for t in (5, 10, 17, 30):
            print(f"   ALL strand-{strand} frac end_dist<= {t}: {sum(1 for d in alled if d<=t)}/{len(alled)}")
    # alt: 5' vs 3' end
    alt = [r for r in recs if r["base"] == "C"]
    for r in alt:
        print(f"   alt read: strand={'-' if r['rev'] else '+'} qpos={r['qpos']} end_dist={r['end_dist']} qlen={r['qlen']} rs={r['rs']}")