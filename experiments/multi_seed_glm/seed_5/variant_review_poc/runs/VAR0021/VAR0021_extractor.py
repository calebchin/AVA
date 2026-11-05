"""VAR0021 custom deep-dive extractor (fetch-based, remote-robust).

Adds on top of the shared extractor:
  - per-read identity of every base call at the locus (incl. 'other' bases)
  - fragment geometry: read1/read2, tlen, distance to BOTH read ends and to the
    FRAGMENT end, offset within the read
  - local +-15bp context pileup built from one fetch over the window
  - mismatch profile positions on alt reads vs ref reads (misalignment check)
  - normal 'other' base identity
"""
import json
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr12", 3563112, "T", "A"
POS0 = POS - 1           # 0-based leftmost
WIN = 15                 # context window bases either side
BQ_LT = 15
L = 0
R = POS0 + WIN
S = POS0 - WIN

DEEP = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0021/VAR0021_deep.json"


def main():
    res = {"locus": f"{CHROM}:{POS} {REF}>{ALT}", "win": WIN}

    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()

        # --- window pileup, built from one fetch over the whole window
        win_rows = {}
        for off in range(-WIN, WIN + 1):
            win_rows[off] = {b: 0 for b in "ACGTN"}
            win_rows[off]["del"] = 0
            win_rows[off]["low_bq"] = 0
        rows = []           # per-read detail AT the locus
        counts = {b: 0 for b in "ACGTN"}
        seen = set()
        for r in bam.fetch(CHROM, S, R + 1):
            if r.is_secondary or (r.flag & 2048) or r.is_duplicate:
                continue
            seq = r.query_sequence
            bq = r.query_qualities
            rec = r.get_aligned_pairs(with_seq=True)
            at_locus = qpos = None
            for (q, refpos, refb) in rec:
                if refpos is None or q is None:
                    # deletion/refskip inside window
                    if refpos is not None and S <= refpos <= R:
                        off = refpos - POS0
                        win_rows[off]["del"] += 1
                    continue
                if S <= refpos <= R:
                    off = refpos - POS0
                    b = seq[q].upper()
                    win_rows[off][b if b in win_rows[off] else "N"] += 1
                    if bq[q] < BQ_LT:
                        win_rows[off]["low_bq"] += 1
                if refpos == POS0:
                    qpos = q
                    at_locus = seq[q].upper()

            if at_locus is None:
                continue  # no base at locus (deletion at locus etc.)
            key = (r.query_name, r.flag, r.reference_start)
            counts[at_locus] = counts.get(at_locus, 0) + 1

            mism = [{"ref_pos1": refpos + 1, "off": refpos - POS0,
                     "read_b": seq[q].upper(), "ref_b": refb.upper(), "bq": bq[q]}
                    for (q, refpos, refb) in rec
                    if refb is not None and q is not None
                    and S <= refpos <= R and seq[q].upper() != refb.upper()]
            # fragment endpoints (0-based)
            mate_end = None
            if r.template_length:
                mate_end = r.reference_start + r.template_length  # right end if tlen>0
                if r.template_length < 0:
                    mate_end = r.next_reference_start + (r.query_length if r.mate_is_reverse else 0)
            # mate_end for negative tlen: fragment start = next_reference_start
            frag_end_dist = None
            if r.template_length > 0:
                frag_start = r.reference_start
                frag_end_dist_far = abs(POS0 - (frag_start + r.template_length))
            elif r.template_length < 0:
                frag_start = r.next_reference_start
                frag_end_dist_far = abs(POS0 - (frag_start - r.template_length))
            else:
                frag_end_dist_far = None
            # distance to nearer true fragment end (both orientations)
            frag_end_distances = None
            if frag_end_dist_far is not None:
                # fragment spans [min(...), max(...)) in 0-based
                a0 = min(r.reference_start, r.next_reference_start) if r.template_length == 0 else \
                    (r.reference_start if r.template_length > 0 else r.next_reference_start)
                b0 = max(r.reference_start, r.next_reference_start) if r.template_length == 0 else \
                    (a0 + abs(r.template_length)) if r.template_length > 0 else a0
                # conservative: tlen is span including both reads when positive
                spans = []
                if r.template_length > 0:
                    spans = [POS0 - a0, (a0 + r.template_length - 1) - POS0]
                elif r.template_length < 0:
                    spans = [POS0 - (r.reference_start - r.query_length) if False else None, None]
                    spans = [None, None]
                frag_end_distances = spans if r.template_length > 0 else None

            rows.append({
                "qname": r.query_name, "flag": r.flag,
                "read1": not r.is_read2, "read2": r.is_read2,
                "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality, "base": at_locus, "bq": bq[qpos],
                "left_off": qpos, "right_off": r.query_length - 1 - qpos,
                "read_len": r.query_length, "aln_len": r.query_alignment_length,
                "tlen": r.template_length, "ref_start": r.reference_start + 1,
                "mate_start1": r.next_reference_start + 1,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "cigar": r.cigarstring,
                "frag_end_dists": frag_end_distances,
                "far_frag_end_dist": frag_end_dist_far,
                "mismatches_in_win": mism,
                "dup": r.is_duplicate, "proper": r.is_proper_pair,
            })

        res[name + "_window_pileup"] = {str(off): dict(v) for off, v in sorted(win_rows.items())}
        res[name + "_per_read"] = rows
        res[name + "_base_counts_locus"] = counts
        bam.close()

    with open(DEEP, "w") as f:
        json.dump(res, f, indent=1)

    for name in ("tumor", "normal"):
        print(f"== {name}: locus base counts (primary, non-dup) {res[name + '_base_counts_locus']}")
        wp = res[name + "_window_pileup"]
        print("   window (-5..+5):")
        for o in range(-5, 6):
            d = wp[str(o)]
            top = {k: v for k, v in d.items() if v and k not in ("low_bq", "del")}
            print(f"     off{o:+>3}: {top}  low_bq={d['low_bq']} del={d['del']}")
        alts = [r for r in res[name + "_per_read"] if r.get("base") == ALT]
        print(f"   ALT reads ({len(alts)}):")
        for r in alts:
            print("     ", {k: r[k] for k in
                            ("qname", "read1", "read2", "strand", "mapq", "bq", "left_off",
                             "right_off", "read_len", "tlen", "nm", "far_frag_end_dist",
                             "ref_start", "cigar")})
            print("        mismatches in window:", r["mismatches_in_win"])
        others = [r for r in res[name + "_per_read"]
                  if r.get("base") is not None and r["base"] not in (REF, ALT)]
        print(f"   OTHER-base reads ({len(others)}):")
        for r in others:
            print("     ", {k: r[k] for k in ("qname", "strand", "mapq", "bq", "left_off",
                                              "read_len", "nm", "read1", "read2")})
            print("        mismatches in window:", r["mismatches_in_win"])
    print("wrote", DEEP)


if __name__ == "__main__":
    main()