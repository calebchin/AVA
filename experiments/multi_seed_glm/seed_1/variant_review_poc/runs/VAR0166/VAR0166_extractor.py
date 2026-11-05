#!/usr/bin/env python
"""VAR0166 custom extractor: derived from the shared extract_pileup_features.py.

Additions (only alignment files opened; no labels/calls):
  1. Calibrated strand-bias test: binomial p of the alt-strand split given this
     site's forward-read fraction among REF reads.
  2. Neighbor base pileup +/-6 bp in tumor and normal (single region fetch).
  3. Wide-window C-recurrence check in NORMAL and TUMOR +/-50 bp around the locus.
  4. Per-alt-read detail: read length, qpos, end distance, mate ref start, template
     length, CIGAR, and ALL mismatches vs a normal-pileup consensus reference.
  5. Normal reads with a non-consensus base at the site (hidden low-level signal).

get_aligned_pairs() yields (query_pos, ref_pos) -- qpos=element[0], refpos=element[1].
"""
import json, sys, time
from collections import Counter
from scipy.stats import binomtest
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 242028396, "T", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0166/evidence_extra.json"


def ok(aln):
    return not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail)


def fetch_region(bam, start0, end0, tries=5):
    last = None
    for i in range(tries):
        try:
            return list(bam.fetch(CHROM, start0, end0))
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise last


def site_qpos(aln, pos0):
    for qp, rp in aln.get_aligned_pairs():
        if rp == pos0:
            return qp
    return None


def base_tally(reads, start0, end0):
    tallies = {p: Counter() for p in range(start0, end0)}
    for aln in reads:
        if not ok(aln) or aln.query_sequence is None:
            continue
        quals = aln.query_qualities
        for qp, rp in aln.get_aligned_pairs():
            if rp is None or qp is None or not (start0 <= rp < end0):
                continue
            tallies[rp][aln.query_sequence[qp].upper()] += 1
    return tallies


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    W0, W1 = POS0 - 150, POS0 + 150
    ex = dict(variant_id="VAR0166", locus=f"{CHROM}:{POS1} T>{ALT}")

    tn = fetch_region(bn, W0, W1)
    tt = fetch_region(bt, W0, W1)
    ex["fetched_reads"] = dict(tumor=len(tt), normal=len(tn))

    tallies_t = base_tally(tt, W0, W1)
    tallies_n = base_tally(tn, W0, W1)
    consensus = {p: c.most_common(1)[0][0] for p, c in tallies_n.items() if c}
    ex["consensus_site_normal"] = consensus.get(POS0)
    ex["consensus_site_tumor"] = (tallies_t[POS0].most_common(1)[0][0] if tallies_t[POS0] else None)

    detail_t = []
    for aln in tt:
        if not ok(aln) or aln.query_sequence is None:
            continue
        qpos = site_qpos(aln, POS0)
        if qpos is None:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        quals = aln.query_qualities
        base = aln.query_sequence[qpos].upper()
        mm = []
        for qp, rp in aln.get_aligned_pairs():
            if rp is None or qp is None or not (W0 <= rp < W1):
                continue
            rb = consensus.get(rp)
            qb = aln.query_sequence[qp].upper()
            if rb and rb != qb:
                mm.append(dict(ref_pos=rp + 1, read_offset=qp, ref=rb, read=qb,
                               bq=(int(quals[qp]) if quals is not None else None)))
        detail_t.append(dict(
            base=base, qname=aln.query_name, fwd=not aln.is_reverse,
            bq=(int(quals[qpos]) if quals is not None else None),
            mapq=int(aln.mapping_quality), read_len=qlen, qpos=qpos,
            end_dist=min(qpos, qlen - 1 - qpos),
            mate_ref_start=int(aln.next_reference_start),
            template_len=int(aln.template_length),
            ref_start=int(aln.reference_start), cigar=aln.cigarstring,
            nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
            mismatches=mm))
    ex["tumor_site_detail"] = detail_t

    r_fwd = sum(1 for r in detail_t if r["base"] == REF and r["fwd"])
    r_rev = sum(1 for r in detail_t if r["base"] == REF and not r["fwd"])
    a_rows = [r for r in detail_t if r["base"] == ALT]
    a_fwd = sum(1 for r in a_rows if r["fwd"])
    a_rev = len(a_rows) - a_fwd
    frac = r_fwd / max(1, r_fwd + r_rev)
    p_cal = binomtest(a_fwd, len(a_rows), frac, alternative="two-sided").pvalue if a_rows else None
    ex["strand_calibrated"] = dict(ref_fwd=r_fwd, ref_rev=r_rev, alt_fwd=a_fwd, alt_rev=a_rev,
                                   ref_fwd_frac=round(frac, 4),
                                   binom_p_alt_split_given_site_frac=round(p_cal, 5) if p_cal else None)

    def neighbors(tallies):
        return [dict(pos1=p + 1, base=consensus.get(p), counts=dict(tallies[p]))
                for p in range(POS0 - 6, POS0 + 7)]
    ex["tumor_neighbors"] = neighbors(tallies_t)
    ex["normal_neighbors"] = neighbors(tallies_n)

    rec_n, rec_t = [], []
    for p in range(POS0 - 50, POS0 + 51):
        if p == POS0:
            continue
        cn, ct = tallies_n[p], tallies_t[p]
        if cn:
            rec_n.append(dict(pos1=p + 1, depth=sum(cn.values()), n_C=cn.get("C", 0)))
        if ct:
            rec_t.append(dict(pos1=p + 1, depth=sum(ct.values()), n_C=ct.get("C", 0)))
    ex["normal_window"] = [r for r in rec_n if r["n_C"]]
    ex["tumor_window"] = [r for r in rec_t if r["n_C"]]

    nn = []
    for aln in tn:
        if not ok(aln) or aln.query_sequence is None:
            continue
        qpos = site_qpos(aln, POS0)
        if qpos is None:
            continue
        quals = aln.query_qualities
        nn.append(dict(base=aln.query_sequence[qpos].upper(), qname=aln.query_name,
                       bq=(int(quals[qpos]) if quals is not None else None),
                       mapq=int(aln.mapping_quality), fwd=not aln.is_reverse, qpos=qpos,
                       read_len=aln.query_length or len(aln.query_sequence)))
    ex["normal_site_detail"] = nn
    ex["normal_nonconsensus_reads"] = [r for r in nn if r["base"] != ex["consensus_site_normal"]]

    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(ex, fh, indent=2)

    print("CONS normal/tumor:", ex["consensus_site_normal"], ex["consensus_site_tumor"],
          "| fetched:", ex["fetched_reads"])
    print("strand_calibrated:", json.dumps(ex["strand_calibrated"]))
    print("TUMOR ALT READS:")
    for r in a_rows:
        print(json.dumps(r))
    print("NORMAL nonconsensus reads at site:", json.dumps(ex["normal_nonconsensus_reads"]))
    print("NORMAL window C>0:", json.dumps(ex["normal_window"]))
    print("TUMOR window C>0:", json.dumps(ex["tumor_window"]))
    print("NORMAL neighbors:", json.dumps(ex["normal_neighbors"]))
    print("TUMOR neighbors:", json.dumps(ex["tumor_neighbors"]))
    print("full extra record:", OUT)


if __name__ == "__main__":
    main()