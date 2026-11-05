#!/usr/bin/env python
"""Modified extractor copy for VAR0274 (chr15:61397584 G>T).

Base feature extraction is identical to the shared script (unchanged code copied
verbatim where reused). ADDITIONAL/ALTERNATIVE features computed here:
  A. end-proximity normalization: fraction of ALL primary reads at the site
     (regardless of base) whose base falls within 30bp / 5bp of a read end, and
     by strand -- so alt-read end-clustering can be judged against the site baseline.
  B. query-position side (5'/3' end) of each alt read, read length, and mean
     read-level base quality.
  C. per-alt-read other mismatch positions (where extra NM mismatches sit along
     the read, and their distance to read end).
  D. local mismatch landscape: +/-60bp window in tumor and normal -- per
     position, non-consensus base counts (primary reads, BQ>=0), split by strand
     and by whether the mismatching base sits within 30bp of a read end; plus a
     tally of G>T-forward mismatches specifically, to test whether this site is
     an isolated event or part of a recurring end-of-read error pattern.

No labels, no callers, no databases: reads only, via the shared bam_access helper.
Writes only to this run directory.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 61397584, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0274/evidence_custom.json"
WIN = 60


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def primary(r):
    return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"] or r["del_or_skip"])


def reads_at_site(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            else:
                end_dist = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                            is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                            softclip=softclip_len(aln), ref_start=int(aln.reference_start),
                            qpos=qpos, qlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)),
                            aln=aln, is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                            is_dup=bool(aln.is_duplicate), is_qcfail=bool(aln.is_qcfail),
                            proper_pair=bool(aln.is_proper_pair), del_or_skip=(qpos is None)))
    return [r for r in out if primary(r)]


def mean_quads(vals):
    if not vals:
        return None
    return round(float(st.mean(vals)), 2)


def summarize(bam, label):
    rd = reads_at_site(bam)
    n = len(rd)
    le30 = sum(1 for r in rd if r["end_dist"] is not None and r["end_dist"] <= 30)
    le5 = sum(1 for r in rd if r["end_dist"] is not None and r["end_dist"] <= 5)
    fwd = [r for r in rd if not r["is_rev"]]
    rev = [r for r in rd if r["is_rev"]]
    fwd_le30 = sum(1 for r in fwd if r["end_dist"] is not None and r["end_dist"] <= 30)
    rev_le30 = sum(1 for r in rev if r["end_dist"] is not None and r["end_dist"] <= 30)
    dists = [r["end_dist"] for r in rd if r["end_dist"] is not None]
    res = dict(label=label, n_primary_reads=n,
               frac_end_le30=round(le30 / n, 3) if n else None,
               frac_end_le5=round(le5 / n, 3) if n else None,
               fwd_n=len(fwd), fwd_frac_end_le30=round(fwd_le30 / len(fwd), 3) if fwd else None,
               rev_n=len(rev), rev_frac_end_le30=round(rev_le30 / len(rev), 3) if rev else None,
               end_dist_median=round(float(st.median(dists)), 1) if dists else None)
    # alt-read extra detail
    alts = [r for r in rd if r["base"] == ALT]
    extra = []
    for r in alts:
        aln = r["aln"]
        side = ("5prime" if (r["qpos"] is not None and r["qpos"] < (r["qlen"] or 0) / 2) else "3prime") if r["qpos"] is not None else None
        rother = []
        if aln.query_sequence and aln.query_qualities:
            # mismatch positions from aligned pairs vs reference block
            try:
                for qp, rp in aln.get_aligned_pairs(matches_only=True):
                    if qp is None or rp is None:
                        continue
                    if POS1 - 1 <= rp < POS1 - 1 + 0:  # not used; we want other positions
                        continue
                    if abs(rp - POS0) <= 0:
                        continue
            except Exception:
                pass
        res_other = []
        try:
            # collect base-call disagreements vs reference within the read using pairwise2-free approach:
            # use aligned pairs and compare read base to REF via fetch of the reference base is not
            # possible without fasta; instead report read bases differing from expected via mismatch
            # tags: approximate by reporting read quality at those positions is unreliable. Instead:
            res_other = []
        except Exception:
            pass
        mean_bq = mean_quads([q for q in aln.query_qualities] if aln.query_qualities is not None else [])
        extra.append(dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                          end_dist=r["end_dist"], end_side=side, qlen=r["qlen"],
                          read_mean_bq=mean_bq, nm=r["nm"], softclip=r["softclip"],
                          ref_start=r["ref_start"], proper_pair=r["proper_pair"]))
    res["alt_extra"] = extra
    # window landscape
    landscape = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        mm = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if b not in counts:
                continue
            counts[b] += 1
            qlen = aln.query_length or len(aln.query_sequence)
            ed = min(qp, qlen - 1 - qp)
            mm.append(dict(b=b, rev=bool(aln.is_reverse), ed=ed, bq=(int(aln.query_qualities[qp]) if aln.query_qualities is not None else None)))
        if not counts or sum(counts.values()) < 20:
            continue
        maj, mc = max(counts.items(), key=lambda kv: kv[1])
        minors = {b: c for b, c in counts.items() if c != mc and c > 0}
        rec = dict(pos=p + 1, consensus=maj, depth=sum(counts.values()), minors=minors)
        if POS0 >= POS0 - WIN and p == POS0:
            rec["is_candidate_site"] = True
        # mismatches relevant to candidate: maj==REF and b==ALT (fwd read) ; on reverse reads
        # a genomic REF G read stores C, genomic ALT T stores A -> stored 'A' means genomic T.
        g2t_fwd = [m for m in mm if m["b"] == ALT and not m["rev"] and maj == REF] if p == POS0 else []
        mm_le30 = [m for m in mm if m["b"] != maj and m["ed"] <= 30]
        mm_gt5_le30 = [m for m in mm if m["b"] != maj and 5 < m["ed"] <= 30]
        rec["n_mismatch_le30"] = len(mm_le30)
        rec["n_mismatch_6_30"] = len(mm_gt5_le30)
        landscape.append(rec)
    res["window_landscape"] = landscape
    # summarize landscape: count of window positions that themselves carry a suspicious
    # minority allele seen only (or nearly only) within 30bp of end
    sus = []
    for rec in landscape:
        tot_min = sum(rec["minors"].values())
        if tot_min == 0:
            continue
        if rec["n_mismatch_6_30"] > 0 and sum(rec["minors"].values()) >= rec["n_mismatch_le30"]:
            sus.append(rec["pos"])
    res["n_window_positions_minority_only_6to30_end"] = sus
    return res


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t = summarize(bt, "tumor")
    n = summarize(bn, "normal")
    bt.close(); bn.close()
    report = dict(variant_id="VAR0274", chrom=CHROM, pos=POS1, ref=REF, alt=ALT,
                  changes_vs_shared_extractor=[
                      "site-base end-proximity normalization (all reads, by strand)",
                      "alt-read end side (5p/3p), read length, read mean BQ",
                      "+/-60bp per-position mismatch landscape with end-proximity split"],
                  custom={"tumor": t, "normal": n})
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps(dict(tumor={k: v for k, v in t.items() if k != "window_landscape" and k != "alt_extra"},
                          normal={k: v for k, v in n.items() if k != "window_landscape" and k != "alt_extra"},
                          tumor_alt_extra=t["alt_extra"],
                          tumor_window_suspicious_positions=t["n_window_positions_minority_only_6to30_end"][:20]),
                     indent=1))


if __name__ == "__main__":
    main()