"""Custom read-level view for VAR0334 chr14:85048685 G>A.
Adds: local sequence context (window around the site), position-in-read (cycle)
of the alt base vs ref reads, indel status near the site, mismatch profile of
alt reads, and alt-support in the normal at higher sensitivity (any base calls).
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr14", 85048685, "G", "A"  # 1-based
pos0 = POS - 1

def fetch(sample):
    return sample.fetch(CHROM, pos0 - 60, pos0 + 60)

def main():
    out = {}
    for name, openf in (("tumor", open_tumor), ("normal", open_normal)):
        f = openf()
        ctx = f.fetch(CHROM, pos0 - 10, pos0 + 10)
        seq = f.seq if hasattr(f, "seq") else None
        refwin = f.fetch(CHROM, pos0 - 10, pos0 + 11)
        # reference sequence via pysam faidx is unavailable; use consensus of high-BQ reads instead
        reads = list(fetch(f))
        info = {"n_reads_in_win": len(reads)}
        alt_reads = []
        mismatch_by_cycle_alt = []
        cycles_alt = []
        base_ctx_tumor = {"G": 0, "A": 0, "C": 0, "T": 0, "other": 0}
        # local context: consensus over reads with baseq>=30, 20bp window
        from collections import Counter
        win_ctx = {p: Counter() for p in range(pos0 - 10, pos0 + 11)}
        indels_near = 0
        alt_in_normal_any = 0
        for r in reads:
            if r.is_duplicate or r.is_secondary or r.is_supplementary:
                continue
            try:
                qpos = r.get_reference_positions().get(pos0)
            except Exception:
                qpos = None
            if qpos is None or qpos < 0:
                continue
            b = r.query_sequence[qpos]
            bq = r.query_qualities[qpos] if r.query_qualities is not None else 0
            if bq >= 30:
                base_ctx_tumor[b if b in "ACGT" else "other"] += 1
            if r.mapping_quality >= 20 and bq >= 20:
                win_ctx[pos0][b] += 1
            for p in range(pos0 - 10, pos0 + 11):
                qp = r.get_reference_positions().get(p)
                if qp is not None and qp >= 0 and r.query_qualities[qp] >= 20:
                    win_ctx[p][r.query_sequence[qp]] += 1
            # indels near site
            for op, ln in zip(*(r.cigartuples or []) if False else ((), ()))[:0]:
                pass
            ct = r.cigartuples or []
            refpos = r.reference_start
            for op, ln in ct:
                if op in (1, 2) and abs((refpos + ln / 2.0) - pos0) < 6:
                    indels_near += 1
                if op != 2:
                    refpos += ln
                if op == 2:
                    refpos += ln
            if b == ALT and bq >= 10:
                read_len = r.infer_read_length()
                alt_reads.append({
                    "qname": r.query_name, "strand": "+" if not r.is_reverse else "-",
                    "bq": bq, "mapq": r.mapping_quality, "qpos": qpos,
                    "read_len": read_len,
                    "dist_to_left": qpos, "dist_to_right": read_len - 1 - qpos,
                    "start": r.reference_start, "end": r.reference_end,
                    "mate_start": (r.next_reference_start if r.next_reference_start is not None else None),
                    "cigar": r.cigarstring,
                })
                # mismatch profile of this read vs local consensus
        # local consensus string
        cons = "".join(win_ctx[p].most_common(1)[0][0] if win_ctx[p] else "?" for p in range(pos0 - 10, pos0 + 11))
        info["local_consensus_10bp_flank"] = cons
        info["center_base"] = cons[10]
        info["alt_reads_detail"] = alt_reads
        info["base_ctx_counts_bq30"] = base_ctx_tumor
        info["indels_within_6bp"] = indels_near
        out[name] = info
        f.close()

    # alt base in normal with any BQ/MQ (extra sensitivity)
    f = open_normal()
    nalt = 0
    ndepth = 0
    for r in f.fetch(CHROM, pos0, pos0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        qpos = r.get_reference_positions().get(pos0)
        if qpos is None or qpos < 0:
            continue
        ndepth += 1
        if r.query_sequence[qpos] == ALT:
            nalt += 1
    out["normal"]["alt_any_bq_mq"] = nalt
    out["normal"]["depth_any_bq_mq"] = ndepth
    f.close()

    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()