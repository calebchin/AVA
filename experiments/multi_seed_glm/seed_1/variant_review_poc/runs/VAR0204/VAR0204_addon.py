#!/usr/bin/env python
"""Custom add-on features for VAR0204 (author's modified copy; NOT the shared script).

Adds: (1) for each primary read overlapping the locus, the reference positions of
its OTHER mismatches (from the MD tag) within +/-60bp, so NM>1 alt reads can be
inspected for a misalignment cluster; (2) indel (I/D) CIGAR events in that window;
(3) a +/-6bp per-position mismatch background over ref-carrying reads (a regional
error cluster would show here).
Output merged into evidence.json under "custom_features".
"""
import json, collections
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr3", 133812997, "C", "G"
POS0 = POS - 1
MWIN = 60   # mismatch-inspection window around locus
DWIN = 6    # indel/context window around locus
EVID = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0204/evidence.json"


def parse_md(md):
    """MD tag -> (mismatch_positions_0based, deletion_positions)."""
    mm, dele = [], []
    if not md:
        return mm, dele
    rpos = 0
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        else:
            rpos += int(num) if num else 0
            num = ""
            if c in "ACGTNacgtn":
                mm.append(rpos)
                rpos += 1
            elif c == "^":  # deletion begins
                j = i + 1
                d = ""
                while j < len(md) and md[j] in "ACGTNacgtn":
                    d += md[j]
                    j += 1
                for k in range(len(d)):
                    dele.append(rpos + k)
                rpos += len(d)
                i = j - 1
            num = ""
        i += 1
    return mm, dele


def locus_reads_with_context(bam, sample):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            base = (a.query_sequence or "")[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
            try:
                md = a.get_tag("MD")
                mm_all, del_all = parse_md(md)
            except KeyError:
                mm_all, del_all = [], []
            other_mm = [p for p in mm_all if POS0 - MWIN <= p <= POS0 + MWIN]
            other_del = [p for p in del_all if POS0 - MWIN <= p <= POS0 + MWIN]
            cigar_other = []
            r = a.reference_start
            if a.cigartuples:
                for op, ln in a.cigartuples:
                    if op == 1 and POS0 - DWIN <= r <= POS0 + DWIN:
                        cigar_other.append("I%d@%d" % (ln, r + 1))
                    elif op == 2 and POS0 - DWIN <= r <= POS0 + DWIN:
                        cigar_other.append("D%d@%d" % (ln, r + 1))
                    if op in (0, 2, 3, 7, 8):
                        r += ln
            out.append(dict(sample=sample, base=base, bq=bq, mapq=int(a.mapping_quality),
                            is_rev=bool(a.is_reverse), ref_start=int(a.reference_start),
                            other_mm_positions=other_mm, other_del_positions=other_del,
                            cigar_other_near=cigar_other))
    return out


def per_position_background(bam, sample, ref_reads):
    """For the +/-6bp window: coverage and mismatch count among primary,
    dup-free reads that carry REF at the locus (background error rate)."""
    ref_qnames = set()
    for r in ref_reads:
        pass  # identities tracked below by ref_start read objects not names; do per-pileup check instead
    rows = []
    cov = collections.defaultdict(lambda: dict(n=0, mm_plus_locus=0, indel=0))
    # map locus-supporting-ref by (ref_start,is_rev,query_position) impossible here;
    # simpler: count mismatches among ALL primary reads not carrying ALT at the locus
    per_read = locus_reads_with_context(bam, sample)
    non_alt = set()
    for r in per_read:
        if r["base"] != ALT:
            non_alt.add((r["ref_start"], r["is_rev"]))
    for col in bam.pileup(CHROM, POS0 - DWIN, POS0 + DWIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - DWIN <= p <= POS0 + DWIN):
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if (int(a.reference_start), bool(a.is_reverse)) not in non_alt:
                continue
            q = pr.query_position
            c = cov[p]
            if q is None:
                c["indel"] += 1
                continue
            c["n"] += 1
            if p == POS0:
                c["mm_plus_locus"] += 1  # the locus itself counts as the candidate
                continue
            rb = None
            try:
                md = a.get_tag("MD")
                mm_all, _ = parse_md(md)
                rb = p in mm_all
            except KeyError:
                rb = False
            if rb:
                c["mm_plus_locus"] += 1
    rows = [dict(pos=p + 1, coverage=cov[p]["n"], mismatch_count=cov[p]["mm_plus_locus"],
                 indel_count=cov[p]["indel"]) for p in sorted(cov)]
    return rows


def summarize(sample, bam):
    reads = locus_reads_with_context(bam, sample)
    alt_r = [r for r in reads if r["base"] == ALT]
    ref_r = [r for r in reads if r["base"] == REF]
    st = dict(sample=sample,
              n_alt=len(alt_r), n_ref=len(ref_r),
              n_alt_with_extra_mm=sum(1 for r in alt_r if r["other_mm_positions"]),
              n_alt_with_indel_near=sum(1 for r in alt_r if r["cigar_other_near"] or r["other_del_positions"]),
              n_ref_with_extra_mm=sum(1 for r in ref_r if r["other_mm_positions"] and not (len(r["other_mm_positions"]) == 0)),
              n_ref_with_indel_near=sum(1 for r in ref_r if r["cigar_other_near"] or r["other_del_positions"]),
              alt_extra_mm_positions=[r["other_mm_positions"] for r in alt_r],
              alt_indel_events=[r["cigar_other_near"] for r in alt_r],
              ref_extra_mm_median_count=None,
              ref_indel_fraction=round(sum(1 for r in ref_r if r["cigar_other_near"] or r["other_del_positions"]) / max(len(ref_r), 1), 3),
              window_mismatch_background=per_position_background(bam, sample, ref_r))
    return st


def main():
    ev = json.load(open(EVID))
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    ev["custom_features"] = dict(addon="VAR0204_addon.py (author's copy; MD-tag mismatch positions, CIGAR indels, +/-6bp background)",
                                 tumor=summarize("tumor", bt),
                                 normal=summarize("normal", bn))
    json.dump(ev, open(EVID, "w"), indent=2)
    t, n = ev["custom_features"]["tumor"], ev["custom_features"]["normal"]
    brief = dict(
        tumor=dict(n_alt=t["n_alt"], n_alt_with_extra_mm=t["n_alt_with_extra_mm"],
                   n_alt_with_indel_near=t["n_alt_with_indel_near"],
                   alt_extra_mm_positions=t["alt_extra_mm_positions"],
                   alt_indel_events=t["alt_indel_events"],
                   ref_indel_fraction=t["ref_indel_fraction"],
                   window_bg=t["window_mismatch_background"]),
        normal=dict(n_alt=n["n_alt"], n_alt_with_extra_mm=n["n_alt_with_extra_mm"],
                    n_alt_with_indel_near=n["n_alt_with_indel_near"],
                    alt_extra_mm_positions=n["alt_extra_mm_positions"],
                    ref_indel_fraction=n["ref_indel_fraction"],
                    window_bg=n["window_mismatch_background"]))
    print(json.dumps(brief, indent=1))


if __name__ == "__main__":
    main()