#!/usr/bin/env python
"""Custom derived-feature scan for VAR0057 chr4:114651204 A>T.

Question this answers: is the alt support a locus-specific signal, or part of a
broader local pattern of low-quality, read-end-clustered mismatches (i.e. a
systematic error context)?

Method (reference sequence derived by majority vote from the pileup itself --
no external FASTA/annotation):
  - window = pos-40 .. pos+40 (GRCh38, 1-based)
  - for every primary read in the window, walk aligned pairs, call mismatches
    (query base != consensus base), and tabulate substitution class, base
    quality, distance to nearest read end, read cycle (qpos), read1/read2,
    strand, and per-read window mismatch count.
"""
import json, sys, os, statistics as st, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr4"
POS1 = 114651204
FLANK = 40
SUBJ = ("A", "T")


def norm(name):
    return "tumor" if "tumor" in name.lower() else "normal"


def scan(bam):
    pos0 = POS1 - 1
    win_lo, win_hi = pos0 - FLANK, pos0 + FLANK
    # pass 1: consensus by majority vote
    votes = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, win_lo, win_hi + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            votes[col.reference_pos][aln.query_sequence[q].upper()] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in votes.items() if c.most_common(1)[0][1] >= 3}

    mism = []
    win_mm_per_read = []
    for col in bam.pileup(CHROM, win_lo, win_hi + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            p, q = col.reference_pos, pr.query_position
            if q is None:
                continue
            base = aln.query_sequence[q].upper()
            refb = consensus.get(p)
            if refb is None:
                continue
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            rec = dict(sample=None, pos=p, ref=refb, alt=base, bq=bq,
                       end_dist=min(q, qlen - 1 - q), qpos=q, qlen=qlen,
                       strand=("-" if aln.is_reverse else "+"),
                       read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                       mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start))
            if base != refb:
                mism.append(rec)
    # per-read window mismatch counts
    seen = collections.defaultdict(int)
    for m in mism:
        seen[(m["ref_start"], m["strand"])] += 1
    win_mm_per_read = sorted(seen.values())

    return dict(window=[win_lo + 1, win_hi + 1], consensus_len=len(consensus),
                n_mismatch_records=len(mism), mismatches=mism,
                per_read_mm_counts=win_mm_per_read)


def summarize(res, name):
    mm = res["mismatches"]
    out = dict(sample=name, window=res["window"], consensus_len=res["consensus_len"],
               n_mismatches=len(mm))
    # per-read window mismatch distribution
    c = res["per_read_mm_counts"]
    if c:
        out["per_read_mm"] = dict(n_reads=len(c), mean=round(st.mean(c), 2),
                                  median=st.median(c), max=max(c), p90=c[int(0.9 * (len(c) - 1))])
    # substitution matrix with median BQ / end_dist
    sub = collections.defaultdict(list)
    for m in mm:
        sub[(m["ref"], m["alt"])].append(m)
    rows = []
    for (r, a), items in sorted(sub.items(), key=lambda kv: -len(kv[1])):
        bqs = [x["bq"] for x in items if x["bq"] is not None]
        eds = [x["end_dist"] for x in items]
        near30 = sum(1 for d in eds if d <= 30)
        fwd = sum(1 for x in items if x["strand"] == "+")
        rows.append(dict(sub=f"{r}>{a}", n=len(items),
                         med_bq=round(st.median(bqs), 1) if bqs else None,
                         lt20_bq=sum(1 for b in bqs if b < 20),
                         med_end=round(st.median(eds), 1) if eds else None,
                         near_end_30=near30,
                         frac_fwd=round(fwd / len(items), 2)))
    out["substitution_table"] = rows

    # subject substitution (A>T) detail
    subj = [m for m in mm if (m["ref"], m["alt"]) == SUBJ and SUBJ[0] != SUBJ[1]]
    cand = [m for m in mm if m["pos"] == POS1 - 1]
    out["subject_sub_all_positions"] = [
        dict(pos=m["pos"] + 1, bq=m["bq"], end=m["end_dist"], strand=m["strand"],
             mapq=m["mapq"], read1=m["read1"], read2=m["read2"], ref_start=m["ref_start"])
        for m in subj]
    out["target_pos_records"] = [
        dict(ref=m["ref"], alt=m["alt"], bq=m["bq"], end=m["end_dist"], strand=m["strand"],
             mapq=m["mapq"], read1=m["read1"], read2=m["read2"], ref_start=m["ref_start"])
        for m in cand]
    # how many other window positions show the subject substitution
    out["other_positions_with_subject_sub"] = sorted(
        {m["pos"] + 1 for m in subj if m["pos"] != POS1 - 1})
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    res = {}
    for bam in (bt, bn):
        name = norm(bam.filename.decode() if isinstance(bam.filename, bytes) else str(bam.filename)) \
            if getattr(bam, "filename", None) else None
        r = scan(bam)
        res[sys.argv[1] if False else ("tumor" if bam is bt else "normal")] = r
    bt.close(); bn.close()
    summary = {k: summarize(v, k) for k, v in res.items()}
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0057/context_scan_VAR0057.json"
    with open(out_path, "w") as fh:
        json.dump(dict(variant_id="VAR0057", chrom=CHROM, pos=POS1,
                       derived="window mismatch-context scan (consensus by majority vote)", **summary),
                  fh, indent=2)
    for k, s in summary.items():
        print(f"== {k} ==")
        print(f"  mismatches in window: {s['n_mismatches']}  per-read: {s.get('per_read_mm')}")
        for r in s["substitution_table"]:
            print("   ", r)
        print(f"  other positions with {SUBJ[0]}>{SUBJ[1]}: {s['other_positions_with_subject_sub']}")
        tgt = s["target_pos_records"]
        print(f"  target-pos records (n={len(tgt)}):")
        for t in tgt:
            print("   ", t)


if __name__ == "__main__":
    main()