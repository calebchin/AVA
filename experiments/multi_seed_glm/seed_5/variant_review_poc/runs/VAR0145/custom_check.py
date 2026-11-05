"""Custom read-level checks for VAR0145 chr21:36348253 A>G (my extractor copy).

Adds beyond the shared extractor (no reference FASTA available, so the
per-position consensus majority base is used as the "reference"):
  1. local background noise profile: at every position within +/-60bp, the
     tally of bases; positions where >5% of reads disagree with the majority
     base are listed (is this site unusually noisy?)
  2. per-alt-read detail: every mismatching base in each alt read and its
     position relative to the variant (is the variant the only mismatch?),
     read placement, mate start, base quality
  3. per-read base context at the site: the 5bp consensus context around the
     variant, from the majority pileup
"""
import sys, os, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr21", 36348253, "A", "G"
WIN = 60


def run(samp, name):
    out = {"sample": name}
    lo, hi = POS - 1 - WIN, POS - 1 + WIN  # 0-based
    pos0 = POS - 1

    # 1. window base tally
    tally = collections.defaultdict(collections.Counter)  # pos -> base counts
    samp.reset()
    for p in samp.pileup(CHROM, lo, hi, truncate=True, stepper="nofilter",
                         min_mapping_quality=0, ignore_overlaps=True,
                         max_depth=10000):
        rp = p.reference_pos
        if not (lo <= rp <= hi):
            continue
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            tally[rp][b] += 1
    noisy = {}
    for rp in sorted(tally):
        c = tally[rp]
        tot = sum(c.values())
        maj, n_maj = c.most_common(1)[0]
        altv = {b: n for b, n in c.items() if b != maj and n >= 2}
        frac = 1.0 - n_maj / tot
        if frac > 0.05 or (altv and any(n / tot > 0.01 for n in altv.values())):
            noisy[rp + 1] = {"maj": maj, "depth": tot,
                             "nonmaj": {b: n for b, n in c.items() if b != maj}}
    out["noisy_positions_window60"] = noisy
    out["all_nonmajority_events_window60"] = sorted(
        ((rp + 1, b, n) for rp, c in tally.items() for b, n in c.items()
         if b != c.most_common(1)[0][0]),
        key=lambda x: -x[2])[:40]
    # consensus context around variant
    ctx = []
    for rp in range(pos0 - 5, pos0 + 6):
        c = tally.get(rp, {})
        ctx.append((rp - pos0, c.most_common(1)[0][0] if c else "?",
                    int(c.get(ALT, 0)) if rp == pos0 else sum(v for b, v in c.items() if b != c.most_common(1)[0][0]) if c else 0))
    out["context_11bp"] = ctx

    # 2. alt read detail
    samp.reset()
    alt_reads = []
    for r in samp.fetch(CHROM, pos0, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        pairs = r.get_aligned_pairs(matches_only=True)
        qseq = r.query_sequence
        qpos_at_site = None
        for qp, rp in pairs:
            if rp == pos0:
                qpos_at_site = qp
                break
        if qpos_at_site is None or qseq[qpos_at_site].upper() != ALT:
            continue
        # majority consensus map for this sample's window
        mm = []
        for qp, rp in pairs:
            if rp is None or not (lo <= rp <= hi):
                continue
            c = tally.get(rp)
            if not c:
                continue
            maj, _ = c.most_common(1)[0]
            if qseq[qp].upper() != maj:
                mm.append({"ref_pos": rp + 1, "read_base": qseq[qp].upper(),
                           "maj": maj, "dist_from_var": rp - pos0})
        bq = r.query_qualities[qpos_at_site] if r.query_qualities else None
        alt_reads.append({
            "qname": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "bq": bq,
            "pos_in_read": qpos_at_site, "read_len": len(qseq),
            "frag_start": r.reference_start + 1,
            "mate_start": (r.next_reference_start + 1) if r.next_reference_start > 0 else None,
            "proper_pair": r.is_proper_pair,
            "nonconsensus_bases_in_win": mm,
        })
    out["alt_read_detail"] = alt_reads
    return out


tu = run(open_tumor(), "tumor")
nu = run(open_normal(), "normal")
res = {"tumor": tu, "normal": nu}
with open(os.path.join(HERE, "custom_check.json"), "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))