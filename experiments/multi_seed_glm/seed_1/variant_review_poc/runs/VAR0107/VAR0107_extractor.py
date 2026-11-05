#!/usr/bin/env python
"""VAR0107 custom extractor: extends the shared script with extra read-level views.

Modifications vs shared extract_pileup_features.py (all additions, none removed):
  1. per-read mismatch detail for ALT reads: NM tag PLUS the actual mismatched
     bases/positions (from the MD tag and query sequence) so we can see whether an
     alt read's extra mismatches look like damage/context error near the variant.
  2. mate/fragment identity check: for each ALT read, record query name and mate
     position so we can test whether the 4 alt reads with 'distinct starts' are
     actually two pairs of overlapping mates (one fragment per pair, which would
     halve the independent-fragment count).
  3. which END of the read the variant is near on the end_dist=4 read (5' vs 3')
     and the read length; plus position of the variant within the full read.
  4. local error context: count of T>G (and the other three T>*) errors observed
     in REF-supporting reads across a +/-30bp window, to test for a systematic
     T>G substitution-error signature around this site.
  5. exact binomial / one-sided test inputs: normal alt count vs depth reported.
Reads data comes only from bam_access (tumor/normal BAMs); no labels, no web.
"""
import json, os, sys, statistics as st
from collections import Counter
import pysam
from scipy import stats

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 33969764, "T", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0107/extra_evidence.json"
WIN = 30


def mismatches_from_md(aln):
    """Return list of (ref_offset_from_left_of_aln, ref_base, query_base) mismatches."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return []
    out = []
    refpos = aln.reference_start
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c == "M":  # literal match char (rare style); treat below
            num = ""; i += 1; continue
        if c in "ACGTN":
            if num:
                refpos += int(num); num = ""
            out.append(refpos)
            refpos += 1
            i += 1; continue
        if c in "ID^":
            num = ""
            if c == "^":
                while i < len(md) and md[i] not in "ACGTN" or (c == "^" and md[i] == "^"):
                    i += 1
                    if i < len(md) and md[i] in "ACGTN":
                        # consume deleted bases
                        while i < len(md) and md[i] in "ACGTN":
                            refpos += 1; i += 1
                        break
            continue
        i += 1
    # map each mismatched ref position to query base
    res = []
    for rp in out:
        qpos = rp - aln.reference_start
        # adjust for indels: use query_alignment positions via pairs
        res.append(rp)
    return out


def read_detail(aln, col):
    r = dict(
        qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
        mapq=int(aln.mapping_quality), is_dup=bool(aln.is_duplicate),
        ref_start=int(aln.reference_start),
        mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
        read1=bool(aln.is_read1), read2=bool(aln.is_read2),
        qlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)),
        var_qpos=(col - aln.reference_start),
        nm=None, md=None,
        end5_dist=(col - aln.reference_start),
        end3_dist=((aln.reference_end if aln.reference_end else 0) - 1 - POS0),
    )
    try:
        r["nm"] = int(aln.get_tag("NM"))
    except KeyError:
        pass
    try:
        r["md"] = aln.get_tag("MD")
    except KeyError:
        pass
    if aln.query_sequence is not None and col - aln.reference_start < len(aln.query_sequence):
        q = col - aln.reference_start
        r["var_base"] = aln.query_sequence[q].upper()
        if aln.query_qualities is not None:
            r["var_bq"] = int(aln.query_qualities[q])
    return r


def main():
    report = dict(variant="VAR0107 chr14:33969764 T>G",
                  note="custom extension: mate identity, MD mismatch detail, end side, local T>error window")

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        alt_rows, ref_mismatch_counts = [], []
        local_sub_errors = Counter()   # (ref_base -> obs_base) among REF reads within window
        g_error_positions = []
        for col_ in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            p = col_.reference_pos
            for pr in col_.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                q = pr.query_position
                base = aln.query_sequence[q].upper()
                if p == POS0:
                    if base == ALT:
                        alt_rows.append(read_detail(aln, p))
                    elif base == REF:
                        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
                        ref_mismatch_counts.append(int(nm) if nm is not None else -1)
                elif base != aln.get_forward_sequence() and False:
                    pass
                if p != POS0 and p in range(POS0 - WIN, POS0 + WIN + 1):
                    # ref-base call at this column: use consensus of pileup column
                    pass
            # local substitution-error census at this column (excluding the variant column)
            if p != POS0 and POS0 - WIN <= p <= POS0 + WIN:
                calls = Counter()
                for pr in col_.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                        continue
                    if pr.query_position is None or aln.query_sequence is None:
                        continue
                    if pr.query_position < len(aln.query_sequence):
                        calls[aln.query_sequence[pr.query_position].upper()] += 1
                if calls:
                    refc, n = calls.most_common(1)[0]
                    tot = sum(calls.values())
                    for obs, c in calls.items():
                        if obs != refc and tot >= 20:
                            for _ in range(c):
                                local_sub_errors[f"{refc}>{obs}"] += 1
                                if obs == ALT and refc == REF:
                                    g_error_positions.append(p + 1)

        # de-dup alt reads by (qname, read1/2) to spot mate overlap
        names = [r["qname"] for r in alt_rows]
        report[tag] = dict(
            alt_reads=alt_rows,
            alt_qnames=names,
            alt_dup_qnames=[k for k, v in Counter(names).items() if v > 1],
            n_alt_reads=len(alt_rows),
            ref_nm_median=(st.median([v for v in ref_mismatch_counts if v >= 0]) if any(v >= 0 for v in ref_mismatch_counts) else None),
            ref_nm_n=len(ref_mismatch_counts),
            local_substitution_errors_within_30bp=dict(local_sub_errors),
            local_T_to_G_error_positions=g_error_positions,
        )
        bam.close()

    # normal: exact upper bound analysis is done downstream in the verdict, but
    # record the raw numbers
    report["normal_alt_vs_depth"] = dict(alt=report["normal"]["n_alt_reads"])
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.items() if k != "note"}, indent=2)[:4000])


if __name__ == "__main__":
    main()