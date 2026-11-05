"""Mismatch profiling of VAR0019 alt reads vs ref-read consensus. VAR0019 agent."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr22", 23941275
POS0 = POS - 1
W = 60  # bp on either side to profile

def load(bam):
    reads = [r for r in bam.fetch(CHROM, POS0 - W, POS0 + W + 1)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and r.query_sequence]
    # consensus from high-MQ NM0 reads covering POS
    consensus = {}
    for r in reads:
        if r.mapping_quality < 55:
            continue
        nm = dict(r.get_tags()).get("NM", 0)
        if nm != 0:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is None or not (POS0 - W <= rp <= POS0 + W):
                continue
            b = r.query_sequence[qp]
            consensus.setdefault(rp, collections.Counter())[b] += 1
    cons = {rp: c.most_common(1)[0][0] for rp, c in consensus.items() if c.most_common(1)[0][1] >= 15}
    return reads, cons

def profile(reads, cons, label):
    print(f"=== {label}: alt-read mismatch profile (window {POS-W}-{POS+W}) ===")
    alt_reads = []
    for r in reads:
        pos_in_q = {rp: qp for qp, rp in r.get_aligned_pairs() if rp is not None}
        if POS0 in pos_in_q and r.query_sequence[pos_in_q[POS0]] == "T":
            alt_reads.append((r, pos_in_q))
    for r, qi in sorted(alt_reads, key=lambda x: x[0].reference_start):
        mism = []
        for qp, rp in r.get_aligned_pairs():
            if rp is None or not POS0 - W <= rp <= POS0 + W:
                continue
            if rp in cons:
                b = r.query_sequence[qp] if qp is not None else None
                bq = r.query_qualities[qp] if qp is not None else 0
                if b != cons[rp]:
                    mism.append(f"{rp+1}{b}(BQ{bq})")
        ins = [c for c in r.cigar if c[0] in (1, 2)]
        print(json.dumps({
            "name": r.query_name.split(":")[-1], "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "start": r.reference_start + 1,
            "nm": dict(r.get_tags()).get("NM"), "cigar_indel": ins,
            "mismatches_in_window": mism,
            "posT_bq": r.query_qualities[qi[POS0]],
        }))
    # ref-read low MQ check
    lq_ref = [(r.query_name.split(':')[-1], r.mapping_quality) for r in reads
              if r.mapping_quality < 30 and not (POS0 in {rp for qp, rp in r.get_aligned_pairs() if rp is not None} and False)]
    for r in reads:
        qi = {rp: qp for qp, rp in r.get_aligned_pairs() if rp is not None}
        base_at_pos = r.query_sequence[qi[POS0]] if POS0 in qi else None
    print(f"{label}: reads with MQ<30 overall:")
    for r in reads:
        if r.mapping_quality < 30:
            qi = {rp: qp for qp, rp in r.get_aligned_pairs() if rp is not None}
            base_at_pos = r.query_sequence[qi[POS0]] if POS0 in qi else "nocover"
            print(f"  {r.query_name.split(':')[-1]} MQ={r.mapping_quality} start={r.reference_start+1} base@POS={base_at_pos}")

for fn, lab in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    bam = fn()
    reads, cons = load(bam)
    profile(reads, cons, lab)
    bam.close()