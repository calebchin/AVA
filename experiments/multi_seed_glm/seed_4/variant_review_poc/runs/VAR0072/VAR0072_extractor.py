"""Custom read-level inspection for VAR0072 (chr7:6135306 C>T).

Modified from the shared extractor's approach: adds (1) exact ref base check at
the locus, (2) per-alt-read base-by-base BQ over a +/-10bp window to see whether
the alt base sits in a low-quality tail, (3) per-alt-read full mismatch list,
(4) windowed noise spectrum (alt-like errors at neighboring positions) and
(5) orientation/coordinate detail for each alt read.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import json  # noqa: E402
from pysam import AlignmentFile  # noqa: F401,E402

CHROM, POS, REF, ALT = "chr7", 6135306, "C", "T"
VPOS = POS - 1  # 0-based


def reads(path):
    f = open_tumor() if path == "tumor" else open_normal()
    return list(f.fetch(CHROM, VPOS - 120, VPOS + 120)), f


def parse(read):
    q = read.query_qualities
    seq = read.query_sequence
    rp = read.reference_start
    bases = []
    for qp, rp_ in read.get_aligned_pairs(matches_only=False):
        if rp_ == VPOS:
            qpos = qp
            return seq, q, qpos, rp_
    return None


def window_seq_bq(read):
    """Base + BQ for positions VPOS-10..VPOS+10 on this read, plus reference-based
    mismatch list."""
    q = read.query_qualities
    seq = read.query_sequence
    out = {}
    ref = None
    # local reference base from the MD-free route: use pileup of the site itself
    for pair in read.get_aligned_pairs(matches_only=True):
        rp_, qpos = pair[1], pair[0]
        if rp_ is None or qpos is None:
            continue
        if rp_ == VPOS:
            out["alt_base"] = seq[qpos]
            out["alt_bq"] = q[qpos]
        if VPOS - 12 <= rp_ <= VPOS + 12:
            out.setdefault("bases", {})[rp_] = (seq[qpos], q[qpos])
    return out


def main():
    report = {"tumor": {}, "normal": {}}
    for sample in ("tumor", "normal"):
        rd, f = reads(sample)
        # locus-level pileup
        for pile in f.pileup(CHROM, VPOS, VPOS + 1, stepper="samtools",
                             min_base_quality=0):
            if pile.reference_pos != VPOS:
                continue
            counts = {}
            for pr in pile.pileups:
                if pr.is_refskip or pr.is_del:
                    continue
                b = pr.alignment.query_sequence[pr.query_position]
                counts[b] = counts.get(b, 0) + 1
            report[sample]["pileup_counts"] = counts
        alts, refs = [], []
        for r in rd:
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            info = window_seq_bq(r)
            if info.get("alt_base") is None:
                continue
            if info["alt_base"] == ALT:
                alts.append(
                    {
                        "name": r.query_name,
                        "strand": "+" if r.is_forward else "-",
                        "start": r.reference_start,
                        "end": r.reference_end,
                        "mapq": r.mapping_quality,
                        "alt_bq": info["alt_bq"],
                        "length": r.query_length,
                        "end_dist_left": VPOS - r.reference_start,
                        "end_dist_right": r.reference_end - 1 - VPOS,
                        "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                        "cigar": r.cigarstring,
                        "mismatches": [],
                        "window": {str(k): v for k, v in info["bases"].items()},
                    }
                )
            elif info["alt_base"] == REF:
                refs.append(info["alt_bq"])
        # per-alt-read mismatch list: compare each aligned base to the local ref
        # allele inferred by majority of ref reads in an extended window
        consensus = {}
        for r in rd:
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            for pair in r.get_aligned_pairs(matches_only=True):
                rp_, qpos = pair[1], pair[0]
                if rp_ is None or qpos is None:
                    continue
                if abs(rp_ - VPOS) > 30:
                    continue
                b = r.query_sequence[qpos]
                consensus.setdefault(rp_, {}).setdefault(b, 0)
                consensus[rp_][b] += 1
        refseq = {p: max(c.items(), key=lambda kv: kv[1]) for p, c in consensus.items()}
        for a in alts:
            rr = [
                refseq.get(p, (None,))[0]
                for p in range(VPOS - 30, VPOS + 31)
            ]
            for pair in next(
                r2
                for r2 in rd
                if r2.query_name == a["name"]
            ).get_aligned_pairs(matches_only=True):
                rp_, qpos = pair[1], pair[0]
                if rp_ is None or qpos is None:
                    continue
                if abs(rp_ - VPOS) > 30:
                    continue
                b = rd[0].query_sequence[qpos] if False else None
            # (mismatch list via direct per-read scan)
            for r2 in rd:
                if r2.query_name != a["name"] or r2.is_secondary or r2.is_unmapped:
                    continue
                for pair in r2.get_aligned_pairs(matches_only=True):
                    rp_, qpos = pair[1], pair[0]
                    if rp_ is None or qpos is None:
                        continue
                    if abs(rp_ - VPOS) > 30:
                        continue
                    b = r2.query_sequence[qpos]
                    rq = r2.query_qualities[qpos]
                    c = refseq.get(rp_)
                    if c is None or b != c[0]:
                        a["mismatches"].append((rp_, b, rq, c and c[0]))
        report[sample]["alt_reads"] = alts
        # reference-base identity at the locus (sanity)
        report[sample]["locus_majority"] = refseq.get(VPOS)
        report[sample]["n_reads_fetched"] = len(rd)
        # window noise: how many reads carry T at neighbouring positions
        noise = {}
        for p in range(VPOS - 12, VPOS + 13):
            if p == VPOS:
                continue
            c = consensus.get(p, {})
            tot = sum(c.values())
            noise[str(p)] = {
                "t": c.get("T", 0),
                "n": tot,
                "frac": round(c.get("T", 0) / tot, 3) if tot else None,
            }
        report[sample]["T_noise"] = noise
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0072/derived.json"
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report["tumor"], indent=2))
    print(json.dumps(report["normal"], indent=2))


if __name__ == "__main__":
    main()