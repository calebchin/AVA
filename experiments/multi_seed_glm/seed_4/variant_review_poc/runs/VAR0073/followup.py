"""Follow-up checks for VAR0073.

1. For each tumor/normal read that shows ALT at the site: find its mate, see if the
   mate also overlaps chr15:70449440 (1-based) and what it shows there.
2. Base counts at rel +7, +8, +2, -4 among ALL reads, split by strand and by
   distance of the mismatching base from the original 3' end of the read.
3. For every read: position of the SITE within the ORIGINAL read (5' end distance),
   to see whether reads calling alt/ref sit in the tail or the middle of the read.
"""
import sys, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 70449440, "T", "G"
ZERO = POS - 1


def site_info(r):
    """(base, bq, dist_from_original_5prime_end) at the site, plus read len."""
    si = None
    for qp, refp in r.get_aligned_pairs(matches_only=True):
        if refp == ZERO:
            si = qp
    if si is None:
        return None
    L = r.query_length
    if not r.is_reverse:
        d5 = si          # bases from original 5' end
    else:
        d5 = L - 1 - si  # for reverse reads, stored seq ref-orient: 5' at right
    return r.query_sequence[si], r.query_qualities[si], d5, L


def mismatch_dists_5prime(r, ctx_consensus):
    """Mismatches within +-20 of site, as (rel_site, base, bq, dist_from_5p)."""
    out = []
    for qp, refp in r.get_aligned_pairs(matches_only=True):
        if not (ZERO - 20 <= refp <= ZERO + 20):
            continue
        b = r.query_sequence[qp]
        q = r.query_qualities[qp]
        if b != ctx_consensus[refp - (ZERO - 20)]:
            L = r.query_length
            d5 = qp if not r.is_reverse else L - 1 - qp
            out.append((refp - ZERO, b, q, d5))
    return out


def main():
    res = {}
    for sample in ("tumor", "normal"):
        f = open_tumor() if sample == "tumor" else open_normal()
        reads = [r for r in f.fetch(CHROM, ZERO - 200, ZERO + 200)
                 if not (r.is_unmapped or r.is_secondary)
                 and r.reference_start <= ZERO and (r.reference_end or 0) > ZERO]
        f.close()
        # consensus +-20
        ctx = {}
        for r in reads:
            for qp, refp in r.get_aligned_pairs(matches_only=True):
                if ZERO - 20 <= refp <= ZERO + 20:
                    ctx.setdefault(refp, {}).setdefault(r.query_sequence[qp], []).append(r.query_qualities[qp])
        consensus = "".join((lambda d: max(d, key=lambda k: len(d[k])))(ctx.get(p, {"N": []}))
                            for p in range(ZERO - 20, ZERO + 21))
        # base counts at interesting rel positions, with dist-from-5' histogram
        rel_pos = [-4, -1, 0, 1, 2, 3, 7, 8]
        pos_tab = {}
        for rp in rel_pos:
            p = ZERO + rp
            tab = []
            for r in reads:
                for qp, refp in r.get_aligned_pairs(matches_only=True):
                    if refp == p:
                        L = r.query_length
                        d5 = qp if not r.is_reverse else L - 1 - qp
                        tab.append((r.query_sequence[qp], r.query_qualities[qp],
                                    "-" if r.is_reverse else "+", d5))
            n_altish = sum(1 for b, q, s, d5 in tab if rp == 0 and b == ALT or rp != 0 and b != consensus[rp + 20] and rp in (-4, 2, 7, 8))
            pos_tab[rp] = {"n": len(tab),
                           "noncons": [x for x in tab if (x[0] != consensus[rp + 20]) or (rp == 0 and x[0] == ALT)],
                           "consensus_base": consensus[rp + 20]}
        # d5 distribution of ALL reads vs alt reads
        d5_all = sorted(site_info(r)[2] for r in reads if site_info(r))
        alt_reads = []
        for r in reads:
            si = site_info(r)
            if si and si[0] == ALT:
                alt_reads.append({
                    "name": r.query_name, "strand": "-" if r.is_reverse else "+",
                    "site_base": si[0], "site_bq": si[1], "dist_from_orig_5p": si[2],
                    "read_len": si[3], "mq": r.mapping_quality,
                    "mismatches": mismatch_dists_5prime(r, consensus),
                    "mate_ref_id": r.next_reference_id,
                    "mate_pos_1based": r.next_reference_start + 1 if r.mate_is_unmapped is False else "unmapped",
                    "mate_unmapped": r.mate_is_unmapped,
                })
        # mates of alt reads: fetch mate and inspect site if overlapping
        mate_info = []
        fm = open_tumor() if sample == "tumor" else open_normal()
        for a in alt_reads:
            r = next((x for x in reads if x.query_name == a["name"]), None)
            mref, mp = r.next_reference_id, r.next_reference_start
            try:
                mate = next(i for i in fm.fetch(CHROM, mp, mp + 400)
                            if i.query_name == a["name"] and i.is_read2 != r.is_read2)
            except StopIteration:
                mate = None
            if mate is None:
                mate_info.append({"name": a["name"], "mate": "not_found_in_region"})
            else:
                si = site_info(mate)
                mate_info.append({
                    "name": a["name"], "mate_start": mate.reference_start + 1,
                    "mate_strand": "-" if mate.is_reverse else "+",
                    "mate_mq": mate.mapping_quality,
                    "mate_overlaps_site": si is not None,
                    "mate_site_base": si[0] if si else None,
                    "mate_site_bq": si[1] if si else None,
                    "mate_mismatches_if_overlaps": mismatch_dists_5prime(mate, consensus) if si else None,
                })
        fm.close()
        res[sample] = {
            "n": len(reads),
            "consensus": consensus,
            "site_is_index": 20,
            "pos_tab": pos_tab,
            "d5_all_reads": [d for d in d5_all],
            "alt_reads": alt_reads,
            "mate_info": mate_info,
        }
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0073/followup.json", "w") as fh:
        json.dump(res, fh, indent=1)
    for s in ("tumor", "normal"):
        r = res[s]
        print(f"===== {s}: n={r['n']} consensus={r['consensus']} (idx20=site)")
        for rp, t in r["pos_tab"].items():
            nc = t["noncons"]
            print(f"  rel{rp:+d} cons={t['consensus_base']} n={t['n']} noncons={[(b,q,st,d5) for b,q,st,d5 in nc]}")
        d5 = r["d5_all_reads"]
        print(f"  site dist-from-original-5'end over ALL reads: min={min(d5)} max={max(d5)}")
        print(f"          {sorted(d5)}")
        for a in r["alt_reads"]:
            print("  ALT read:", a["name"], a["strand"], "bq", a["site_bq"], "d5'", a["dist_from_orig_5p"],
                  "/", a["read_len"], "mism(rel,base,bq,d5p):", a["mismatches"])
        print("  mates:", json.dumps(r["mate_info"], default=str))


if __name__ == "__main__":
    main()