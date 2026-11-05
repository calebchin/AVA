"""Custom read-level view for VAR0334 chr14:85048685 G>A (v2)."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

CHROM, POS, REF, ALT = "chr14", 85048685, "G", "A"
pos0 = POS - 1

def refquery(r):
    """dict ref_pos -> query_index, using get_reference_positions."""
    pos = r.get_reference_positions()
    s = r.query_alignment_start
    return {p: s + i for i, p in enumerate(pos)}

def main():
    out = {}
    for name, openf in (("tumor", open_tumor), ("normal", open_normal)):
        f = openf()
        reads = [r for r in f.fetch(CHROM, pos0 - 60, pos0 + 60)]
        win = range(pos0 - 10, pos0 + 11)
        win_ctx = {p: Counter() for p in win}
        site_calls = Counter()
        alt_detail = []
        indels_near = 0
        depth = 0
        for r in reads:
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            m = refquery(r)
            if pos0 not in m:
                continue
            depth += 1
            qi = m[pos0]
            b = r.query_sequence[qi]
            bq = r.query_qualities[qi] if r.query_qualities is not None else 0
            if r.mapping_quality >= 20 and bq >= 20:
                site_calls[b] += 1
                for p in win:
                    if p in m:
                        q2 = m[p]
                        if r.query_qualities[q2] >= 20:
                            win_ctx[p][r.query_sequence[q2]] += 1
            if b == ALT and bq >= 10:
                rl = len(r.query_sequence)
                alt_detail.append({
                    "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
                    "bq": int(bq), "mapq": r.mapping_quality,
                    "qpos": qi, "read_len": rl,
                    "dist_left": qi, "dist_right": rl - 1 - qi,
                    "start": r.reference_start, "end": r.reference_end,
                    "insert_size": r.template_length,
                    "cigar": r.cigarstring,
                    "mate_offtarget": bool(r.next_reference_id is not None and r.next_reference_id != r.reference_id),
                })
            # indels within 6bp
            refpos = r.reference_start
            for op, ln in (r.cigartuples or []):
                if op in (1, 2) and abs(((refpos if op == 2 else refpos) + ln / 2.0) - pos0) < 6:
                    indels_near += 1
                if op not in (1,):  # insertion consumes no ref
                    pass
                if op == 0 or op == 2:
                    refpos += ln
        cons = "".join(win_ctx[p].most_common(1)[0][0] if win_ctx[p] else "?" for p in win)
        out[name] = {
            "depth_site": depth,
            "site_calls_mq20_bq20": dict(site_calls),
            "local_consensus_ctx": cons,
            "center_base": cons[10],
            "alt_detail": alt_detail,
            "indels_within_6bp": indels_near,
        }
        f.close()
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()