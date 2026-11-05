#!/usr/bin/env python
"""Custom second-pass features for VAR0333 chr14:84553147 G>T (my own copy-derived view).

Changed vs the shared extractor:
  - window pileup (locus +/- 30 bp) instead of single column, to profile neighboring
    mismatches in each alt read (context of misalignment) and local indel burden;
  - mate/fragment info per alt read (read1/read2 flags, mate position) to test for
    paired-end overlap stacking of the same fragment;
  - per-read count of other mismatch positions within the window besides the locus;
  - per-base mismatch profile averaged over reads at each offset.
Read-only: uses bam_access.open_tumor / open_normal like the shared script.
"""
import json, os, sys, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr14", 84553147     # 1-based
POS0 = POS - 1
REF, ALT = "G", "T"
WIN = 30

def window_profile(bam, label):
    out = {}
    # consensus (majority) base per window column among primary reads
    col_bases = collections.defaultdict(list)          # refpos -> list of (read, qpos, phase)
    alt_reads = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - WIN <= p <= POS0 + WIN):
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                col_bases[p].append(None)
                continue
            base = a.query_sequence[pr.query_position].upper()
            bq = a.query_qualities[pr.query_position] if a.query_qualities else None
            entry = dict(name=a.query_name, base=base, bq=bq, qpos=pr.query_position,
                         rev=a.is_reverse, ref_start=int(a.reference_start),
                         read1=a.is_read1, read2=a.is_read2,
                         mate_ref=int(a.next_reference_start), mate_rev=a.mate_is_reverse)
            col_bases[p].append(entry)
            if p == POS0 and base == ALT:
                alt_reads.append(entry)
    consensus = {}
    for p, lst in col_bases.items():
        cnt = collections.Counter(e["base"] for e in lst if e)
        if cnt:
            consensus[p] = cnt.most_common(1)[0][0]
    # consensus of consensus = reference at locus; sanity: locus consensus
    out["locus_consensus_base"] = consensus.get(POS0)

    rows = []
    for e in alt_reads:
        # per-position mismatches vs consensus for this read within window
        mism, indel_near = 0, 0
        detail = []
        name = e["name"]
        for p, lst in col_bases.items():
            match = [x for x in lst if x and x["name"] == name]
            if not match:
                continue
            x = match[0]
            cb = consensus.get(p)
            if cb is None:
                continue
            if x["base"] != cb:
                mism += 1
                detail.append(dict(pos=p + 1, base=x["base"], bq=x["bq"],
                                   dist=str(p + 1 - POS)))
            else:
                indel_near += 0
        rows.append(dict(name=name, strand=("-" if e["rev"] else "+"),
                         read1=e["read1"], read2=e["read2"],
                         ref_start=e["ref_start"] + 1, mate_ref=e["mate_ref"] + 1,
                         mismatches_in_31bp_window=mism,
                         locus_base=e["base"], mismatch_detail=detail))
    out["alt_read_window_rows"] = rows
    # background: fraction of reads at locus with >=1 window mismatch, overall
    n_window_mismatch_reads = len({r["name"] for r in rows if r["mismatches_in_31bp_window"] > 0})
    out["alt_reads_with_secondary_window_mismatch"] = n_window_mismatch_reads
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = {"pos": POS, "ref": REF, "alt": ALT, "window_bp": WIN,
           "tumor": window_profile(bt, "tumor"),
           "normal": window_profile(bn, "normal")}
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0333/custom_features.json", "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()