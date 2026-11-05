# Custom per-read context probe for VAR0157 chr15:50509430 C>G (read-only custom view).
import sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 50509430, "C", "G"
POS0 = POS1 - 1

def probe(sample_name, bam):
    print(f"===== {sample_name} =====")
    fetched = list(bam.fetch(CHROM, POS0, POS1))
    alt_reads, ref_reads = [], []
    for a in fetched:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        # find query position of POS0 via reference positions
        qpos = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = a.query_sequence[qpos].upper()
        bq = int(a.query_qualities[qpos])
        qlen = a.query_length
        end_dist = min(qpos, qlen - 1 - qpos)
        rec = dict(base=base, bq=bq, mapq=a.mapping_quality, rev=a.is_reverse,
                   end_dist=end_dist, qpos=qpos, qlen=qlen,
                   ref_start=a.reference_start, cigar=a.cigarstring,
                   nm=a.get_tag("NM") if a.has_tag("NM") else None,
                   start=a.query_name, mate_rev=a.mate_is_reverse,
                   ins_size=a.template_length)
        # local context +/-10bp sequence in read and local mismatch burden in window
        lo, hi = max(0, qpos - 10), min(qlen, qpos + 11)
        rec["ctx"] = a.query_sequence[lo:hi]
        rec["ctx_bq"] = list(a.query_qualities[lo:hi])
        (alt_reads if base == ALT else ref_reads).append(rec)

    print(f"spanning primary reads: {len(alt_reads)+len(ref_reads)} alt={len(alt_reads)}")
    for r in alt_reads:
        print("ALT  ", r)
    # ref reads near read-end (end_dist<=8) context, to see if ref bases at similar read positions
    # also show mismatch pattern: count ref reads whose base differs from ref anywhere in +/-10 window
    diffs = []
    for r in ref_reads[:0]:
        pass
    # local error context: for all reads, count non-reference-ish mismatches vs expected? no reference seq; instead
    # report the dominant base at each nearby read offset among ref reads as pseudo-consensus, then
    # count mismatches per alt read against that pseudo-consensus.
    from collections import Counter, defaultdict
    qlen_by_off = defaultdict(Counter)
    for r in ref_reads:
        # reconstruct read-offset -> base relative to variant qpos
        seq = r["ctx"]; lo = r["qpos"] - (10 if r["qpos"] >= 10 else r["qpos"])
        # simpler: realign by using aligned ref positions
    # instead: per-offset base frequencies using ref positions
    pos_counter = defaultdict(Counter)  # ref_pos -> base counts among ref reads
    for a in fetched:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or a.query_sequence is None:
            continue
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if POS0 - 15 <= rp <= POS0 + 15:
                pos_counter[rp][a.query_sequence[qp].upper()] += 1
    print("--- local pileup by ref position (window +/-15; counts A/C/G/T among primary reads) ---")
    for rp in sorted(pos_counter):
        c = pos_counter[rp]
        tot = sum(c.values())
        flag = " <== variant" if rp == POS0 else ""
        print(f"+{rp-POS0:+d} tot={tot:3d} {dict(c.most_common())}{flag}")
    print()

t = bam_access.open_tumor()
probe("TUMOR", t)
n = bam_access.open_normal()
probe("NORMAL", n)