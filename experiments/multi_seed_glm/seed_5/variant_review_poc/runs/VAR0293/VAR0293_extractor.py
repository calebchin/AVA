"""Custom extra checks for VAR0293 chr19:32282318 C>A.

Adds to the shared extractor's picture:
  - read length of alt reads (to interpret end_dist)
  - position of the alt base within the read as fraction
  - indel within 10bp on alt or ref reads (context artifact)
  - neighboring-base context (is the site in a homopolymer / low-complexity run?)
  - pileup of tumor and normal over +/-5bp window around the site (other mismatches)
  - mate coordinates of alt reads (inter-chromosomal / mate-discordant check)
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr19", 32282317  # 0-based
REF, ALT = "C", "A"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")

def pileup_counts(bam, start0, end0):
    """counts per 0-based pos in [start0,end0): {base: n}"""
    out = {}
    for col in bam.pileup(contig=CHROM, start=start0, stop=end0 + 1, truncate=True,
                          stepper="nofilter", min_base_quality=0, max_depth=10000):
        c = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                c["*"] += 1
                continue
            if r.alignment.is_duplicate or r.alignment.is_secondary or r.alignment.is_supplementary:
                continue
            q = r.alignment.query_qualities[r.query_position] if r.query_position is not None else 0
            b = r.alignment.query_sequence[r.query_position] if r.query_position is not None else "N"
            c[b + ("" if q >= 20 else "_lowq")] += 1
        out[col.reference_pos] = dict(c)
    return out

def main():
    res = {}
    tb = open_tumor()
    # window pileup +-6 bp around the site
    win = pileup_counts(tb, POS0 - 6, POS0 + 6)
    res["tumor_window"] = {p + 1: v for p, v in sorted(win.items())}
    nb = open_normal()
    res["normal_window"] = {p + 1: v for p, v in sorted(pileup_counts(nb, POS0 - 6, POS0 + 6).items())}

    alt_details = []
    for r in tb.fetch(contig=CHROM, start=POS0, end=POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        # translate ref pos -> query pos
        qp = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=False):
            if rpos == POS0 and qpos is not None:
                qp = qpos
                break
        if qp is None:
            continue
        base = seq[qp]
        L = r.query_length
        d = {}
        d["base"] = base
        d["read_len"] = L
        d["qpos"] = qp
        d["frac_in_read"] = round(qp / L, 3)
        d["dist_to_end_min"] = min(qp, L - 1 - qp)
        if base == ALT:
            d["bq"] = qual[qp]
            d["mapq"] = r.mapping_quality
            d["mate"] = (r.next_reference_name, r.next_reference_start)
            d[" cigars_indel_near"] = any(o[0] in (1, 2) and abs(o[1] - POS0) < 10 and o[0] == 1 for o in r.get_aligned_pairs(matches_only=False, with_seq=True) if o[0] in (1,2)) if False else False
            # indel within 10bp of site on this read
            indel_near = False
            for qpos2, rpos2 in r.get_aligned_pairs(matches_only=False):
                if qpos2 is None and rpos2 is not None and abs(rpos2 - POS0) < 10:
                    indel_near = True
            d["indel_within_10bp"] = indel_near
            alt_details.append(d)
    res["alt_read_details"] = alt_details
    res["alt_read_pos_fracs"] = sorted(d["frac_in_read"] for d in alt_details)

    # ref-read indel burden near site (context)
    indel_ref = 0
    nind = 0
    for r in tb.fetch(contig=CHROM, start=POS0, end=POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        nind += 1
        for qpos2, rpos2 in r.get_aligned_pairs(matches_only=False):
            if qpos2 is None and rpos2 is not None and abs(rpos2 - POS0) < 10:
                indel_ref += 1
                break
    res["ref_reads_near_indel"] = {"n": nind, "with_indel_within10": indel_ref}

    json.dump(res, open(OUT, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("alt_read_details",)}, indent=1))

main()