#!/usr/bin/env python
"""VAR0161 custom extractor (copy of shared extract_pileup_features.py + additions).

Changes vs the shared script (documented for the adjudication record):
  1. Added a targeted 'extra' section computed here:
     - the identity/BQ/strand of the non-REF-non-ALT ('other') read at the site;
     - mate cross-check: for each ALT read, fetch its mate and report whether the
       mate also covers the locus and which base it carries (overlap confirmation);
     - local consensus-mismatch profile over +/-30 bp: at each column in the window
       the majority base among primary reads with BQ>=20 defines the consensus; we
       report for each ALT read how many window columns it disagrees with, and the
       same statistic for REF reads as a per-sample baseline.
  2. Everything upstream (pileup call, feature names, aggregations) is unchanged.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 67605863, "C", "T"
POS0 = POS1 - 1
WINDOW = 30


def collect(aln_file):
    """Collect (read_id, aln, qpos, base, bq) at the focal site, primary only."""
    rows = []
    for col in aln_file.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rows.append((aln.query_name, aln, qpos, base, bq))
    return rows


def window_consensus_disagreement(aln_file, read_names):
    """Majority-consensus over POS0-WINDOW..POS0+WINDOW; per-read disagreement count."""
    lo, hi = POS0 - WINDOW, POS0 + WINDOW
    cols = {}
    for col in aln_file.pileup(CHROM, lo, hi, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=20, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo <= p < hi) or p == POS0:
            continue
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            bq = aln.query_qualities[q] if aln.query_qualities is not None else 0
            if bq < 20:
                continue
            c[aln.query_sequence[q].upper()] += 1
        if c:
            cols[p] = c.most_common(1)[0][0]
    out = {}
    for name in read_names:
        n_dis = 0
        n_cols = 0
        for col in aln_file.pileup(CHROM, lo, hi, stepper="nofilter",
                                   max_depth=1_000_000, min_base_quality=0,
                                   ignore_overlaps=False):
            p = col.reference_pos
            if p not in cols or p == POS0:
                continue
            for pr in col.pileups:
                if pr.alignment.query_name != name:
                    continue
                q = pr.query_position
                if q is None or pr.alignment.query_sequence is None:
                    continue
                n_cols += 1
                if pr.alignment.query_sequence[q].upper() != cols[p]:
                    n_dis += 1
        out[name] = dict(col_count=n_cols, disagree=n_dis)
    return cols, out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {}

    # --- tumor focal site ---
    t_rows = collect(bt)
    alt_rows = [r for r in t_rows if r[3] == ALT]
    oth_rows = [r for r in t_rows if r[3] not in (REF, ALT)]
    report["tumor_site"] = dict(
        primary=len(t_rows), alt=len(alt_rows), other=[(r[0], r[3], r[4]) for r in oth_rows])

    # mate cross-check for ALT reads
    mates = []
    for name, aln, qpos, base, bq in alt_rows:
        try:
            m = bt.mate(aln)
        except (ValueError, OSError):
            m = None
        m_info = None
        if m is not None:
            m_info = dict(
                mate_name=m.query_name, mate_rev=m.is_reverse, mate_pos=m.reference_start + 1,
                mate_spans_site=(m.reference_start <= POS0 < m.reference_end) if m.reference_end else False)
            # which base the mate carries at the site, if it covers it
            if m_info["mate_spans_site"] and m.query_sequence is not None:
                for qp, rp in m.get_aligned_pairs(matches_only=True) if m.get_aligned_pairs() else []:
                    if rp == POS0:
                        m_info["mate_base"] = m.query_sequence[qp].upper()
                        m_info["mate_bq"] = int(m.query_qualities[qp]) if m.query_qualities else None
                        break
        mates.append(dict(
            read=name, strand=("-" if aln.is_reverse else "+"), bq=bq,
            cigar=aln.cigarstring, ref_start=aln.reference_start + 1,
            mapq=aln.mapping_quality, mate=m_info,
            tlen=aln.template_length, insert_summary=(aln.is_proper_pair)))
    report["alt_mate_check"] = mates

    # local consensus mismatch profile (tumor)
    alt_names = [r[0] for r in alt_rows]
    ref_names = [r[0] for r in t_rows if r[3] == REF][:20]
    cols, dis = window_consensus_disagreement(bt, alt_names + ref_names)
    report["tumor_local_context"] = dict(
        window_half=WINDOW, n_consensus_cols=len(cols),
        alt_reads=dis, ref_reads_baseline=dis)

    # normal low-quality noise scan: any C-mismatch at all with BQ<25?
    n_rows = collect(bn)
    report["normal_site"] = dict(primary=len(n_rows), alt=sum(1 for r in n_rows if r[3] == ALT),
                                 base_counts=dict(Counter(r[3] for r in n_rows)))

    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/"
              "variant_review_poc/runs/VAR0161/extra_features.json", "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()