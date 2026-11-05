"""VAR0073 custom read-level extractor.

Differences from the shared script (all additions, no shared-file changes):
  1. Consensus reference context +/-20bp (from ref-supporting reads) to see local
     sequence composition around the candidate.
  2. Per-position pileup table in a +/-15bp window (total/mismatch counts) to spot
     neighbouring mismatch clusters or nearby variants riding the same reads.
  3. Per-read detail for EVERY read overlapping the site: strand, MQ, NM, CIGAR
     I/D ops and their distance to the site, soft clips, mate info, and the actual
     base+BQ the read shows at the candidate position.
  4. For alt reads: positions of all their mismatches vs the local ref consensus,
     so we can tell if NM=3 mismatches sit clustered at the read end.
  5. Full window +/-30bp for each alt read to see if the alt base sits inside a
     low-complexity / homopolymer stretch.
"""
import sys, os, json, math
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr15"
POS = 70449440          # 1-based
REF = "T"
ALT = "G"
ZERO = POS - 1          # 0-based


def fetch_reads(sample):
    f = open_tumor() if sample == "tumor" else open_normal()
    reads = []
    for r in f.fetch(CHROM, ZERO - 120, ZERO + 120):
        if r.is_unmapped or r.is_secondary:
            continue
        if r.reference_start > ZERO or r.reference_end <= ZERO:
            continue
        reads.append(r)
    f.close()
    return reads


def base_at_read(r):
    """Return (base, bq) the read shows at the candidate position, or None."""
    pos0 = ZERO
    for qp, refp in r.get_aligned_pairs(matches_only=True):
        if refp == pos0:
            return r.query_sequence[qp], r.query_qualities[qp]
    return None


def read_mismatch_positions(r, alt_base):
    """Positions (relative to read start) of aligned bases that were called as a
    substitution at the site only -- here we just report the read's aligned pairs
    that differ from the local consensus built by the caller."""
    return None  # filled in main


def main():
    out = {"variant_id": "VAR0073", "chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT}
    for sample in ("tumor", "normal"):
        reads = fetch_reads(sample)
        # consensus context from all reads, per position -20..+20
        ctx = {}
        cov = {}
        for r in reads:
            for qp, refp in r.get_aligned_pairs(matches_only=True):
                if ZERO - 20 <= refp <= ZERO + 20:
                    b = r.query_sequence[qp]
                    q = r.query_qualities[qp]
                    d = ctx.setdefault(refp, {})
                    d[b] = d.get(b, 0) + 1
                    cov.setdefault(refp, []).append(q)
        rel = lambda refp: refp - ZERO
        consensus = "".join(max(ctx.get(p, {"N": 0}), key=lambda k: ctx.get(p, {"N": 0})[k])
                            for p in range(ZERO - 20, ZERO + 21))
        # per-position window pileup -20..+20 (non-ref fraction)
        window = []
        for p in range(ZERO - 15, ZERO + 16):
            d = ctx.get(p, {})
            tot = sum(d.values())
            top = max(d.values()) if d else 0
            nonref = tot - d.get(consensus[p - (ZERO - 20)], 0) if p != ZERO else tot - d.get(REF, 0)
            window.append({"rel": rel(p), "cov": tot, "nonref": nonref,
                           "counts": {k: v for k, v in d.items() if v > 0 and rel(p) in (-4, -3, -2, -1, 0, 1, 2, 3, 4)}})
        # per-read detail
        reads_detail = []
        for r in reads:
            b_at = base_at_read(r)
            cigar_stats = r.get_cigar_stats()[0]  # counts per op: M I D N S H P =
            ndel = cigar_stats[2]; nins = cigar_stats[1]; nsoft = cigar_stats[4]
            # CIGAR I/D positions relative to the site
            indel_near = []
            rp = r.reference_start
            qi = 0
            for op, ln in zip(*_cigar(r)):
                if op in (0, 7, 8):      # M/= X
                    rp += ln; qi += ln
                elif op == 1:            # I
                    indel_near.append(("I", rp, qi))
                    qi += ln
                elif op == 2:            # D
                    indel_near.append(("D", rp, qi))
                    rp += ln
                elif op == 4:            # S
                    qi += ln
            indel_near = [f"{t}@{p}({abs(p-ZERO)}bp)" for t, p, qi in indel_near if abs(p - ZERO) <= 30]
            mate_same_alt = None
            reads_detail.append({
                "name": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "start": r.reference_start + 1,
                "mq": r.mapping_quality,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "n_del": ndel, "n_ins": nins, "n_soft": nsoft,
                "indels_within_30": indel_near,
                "dup": r.is_duplicate, "supp": r.is_supplementary,
                "proper": r.is_proper_pair,
                "base_at_site": b_at[0] if b_at else None,
                "bq_at_site": b_at[1] if b_at else None,
                "read_len": r.query_length,
                "mate_pos": f"{r.next_reference_id}:{r.next_reference_start+1}",
                "template_len": r.template_length,
            })
        # alt reads: full mismatch detail -- list every aligned base that differs
        # from the local consensus (positions relative to read)
        alt_reads_extra = []
        for r in reads:
            b_at = base_at_read(r)
            if not b_at or b_at[0] != ALT:
                continue
            mism = []
            rp = r.reference_start
            for qp, refp0 in r.get_aligned_pairs(matches_only=True):
                b = r.query_sequence[qp]
                q = r.query_qualities[qp]
                c = ctx.get(refp0, {}).get(b, 0)
                tot = sum(ctx.get(refp0, {}).values())
                if not (ZERO - 20 <= refp0 <= ZERO + 20):
                    continue
                if b != consensus[refp0 - (ZERO - 20)]:
                    mism.append({"rel_site": refp0 - ZERO, "base": b, "bq": q,
                                 "consensus_frac": c / tot if tot else None,
                                 "read_rel": qp})
            # sequence context +/-6 around the site within the read
            si = None
            seq = r.query_sequence
            for qp, refp0 in r.get_aligned_pairs(matches_only=True):
                if refp0 == ZERO:
                    si = qp
            ctx_read = seq[max(0, si - 6):si + 7] if si is not None else None
            alt_reads_extra.append({
                "name": r.query_name, "strand": "-" if r.is_reverse else "+",
                "bq_at_site": b_at[1], "read_seq_ctx": ctx_read,
                "site_idx_in_read": si, "read_len": r.query_length,
                "mismatches_vs_consensus": sorted(mism, key=lambda m: -m["bq"]),
            })
        out[sample] = {
            "n_reads_overlapping": len(reads),
            "consensus_ctx_minus21_plus21": consensus,
            "site_char_index": 20,
            "window": window,
            "reads": reads_detail,
            "alt_reads_detail": alt_reads_extra,
        }
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0073/custom_view.json", "w") as fh:
        json.dump(out, fh, indent=1)
    # console summary
    for sample in ("tumor", "normal"):
        s = out[sample]
        print(f"== {sample} ctx(-20..+20): {s['consensus_ctx_minus21_plus21']}")
        print(f"   window rel -8..+8 cov/nonref:")
        for w in s["window"]:
            if -8 <= w["rel"] <= 8:
                print(f"      {w['rel']:+d}  cov={w['cov']:3d} nonref={w['nonref']:2d} {w['counts']}")
        print("   reads:")
        for rr in s["reads"]:
            tag = "ALT" if rr["base_at_site"] == ALT else "ref"
            print(f"      {tag} {rr['name']} {rr['strand']} start={rr['start']} mq={rr['mq']} "
                  f"nm={rr['nm']} del={rr['n_del']} ins={rr['n_ins']} soft={rr['n_soft']} "
                  f"indels30={rr['indels_within_30']} dup={rr['dup']} base={rr['base_at_site']}/"
                  f"bq{rr['bq_at_site']} tlen={rr['template_len']}")
        print("   alt-read mismatch detail:")
        for a in s["alt_reads_detail"]:
            print(f"      {a['name']} {a['strand']} ctx={a['read_seq_ctx']} bq={a['bq_at_site']} "
                  f"mism={a['mismatches_vs_consensus']}")


def _cigar(r):
    """Return (ops, lengths) lists from the CIGAR string."""
    ops, lens = [], []
    code = r.cigarstring
    if not code:
        return ops, lens
    num = ""
    for ch in code:
        if ch.isdigit():
            num += ch
        else:
            ops.append(_OP[ch]); lens.append(int(num)); num = ""
    return ops, lens


_OP = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}

if __name__ == "__main__":
    main()