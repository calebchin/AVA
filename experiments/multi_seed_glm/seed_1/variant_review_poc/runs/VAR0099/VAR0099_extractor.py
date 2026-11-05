#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0099.

Changes vs shared script (all additions only; core filtering identical):
  1. Mate-read support: for each tumor alt fragment, fetch its mate and report
     whether the mate spans the locus and which base it calls there.
  2. Neighbor-context window: for +/-10bp around the locus, count non-ref
     mismatching bases among the alt-calling reads vs ref-calling reads
     (detects a local misalignment/error cluster carried by the alt reads).
  3. Read-position offset (qpos) of each alt base, plus full read length.
  4. Local base composition at the locus position in alt reads' immediate
     read context (bp adjacent to the variant inside each alt read).
  5. Dedup fragment-level alt support (drop duplicate-marked reads).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if "scripts" in os.path.abspath(__file__) else "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 25862917 - 1  # 0-based
CHROM = "chr14"


def pileup_col(bam, pos0):
    """Return list of primary non-dup pileup entries (aln, qpos) at pos0."""
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            out.append((aln, pr.query_position))
    return out


def main():
    tumor = bam_access.open_tumor()

    # ---- alt reads at the locus: include duplicates explicitly ----
    alt_entries, ref_entries, dup_alt_entries = [], [], []
    for col in tumor.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                            max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            if base == "A" and aln.is_duplicate:
                dup_alt_entries.append(aln)
            elif base == "A":
                alt_entries.append((aln, pr.query_position))
            elif base == "T":
                ref_entries.append((aln, pr.query_position))
    ref_dup_count = sum(1 for aln, _ in ref_entries if False)
    dup_info = []
    for daln in dup_alt_entries:
        dup_info.append(dict(qname=daln.query_name, ref_start=int(daln.reference_start),
                             is_rev=daln.is_reverse))

    # ---- 1. mate support: fetch mates by next_reference_start ----
    def base_at(mate, target):
        refp = mate.reference_start
        qi = 0
        for op, ln in (mate.cigartuples or []):
            if op in (0, 7, 8):
                if refp <= target < refp + ln:
                    qi += target - refp
                    return qi
                qi += ln; refp += ln
            elif op in (1, 4):
                qi += ln
            elif op in (2, 3, 5):
                refp += ln
        return None

    mate_report = []
    for aln, qpos in alt_entries:
        status = dict(qname=aln.query_name)
        if aln.mate_is_unmapped or aln.next_reference_id < 0:
            status.update(mate_status="mate_unmapped")
            mate_report.append(status)
            continue
        mstart = aln.next_reference_start
        same_read = {}
        for mate in tumor.fetch(CHROM, mstart, mstart + 1):
            if mate.query_name == aln.query_name and mate.is_read2 != aln.is_read2 \
               and not mate.is_secondary and not mate.is_supplementary:
                same_read.setdefault(mate.query_name, mate)
        if not same_read:
            status.update(mate_status="not_found_in_file")
            mate_report.append(status)
            continue
        mate = list(same_read.values())[0]
        qi = base_at(mate, POS0)
        base = mate.query_sequence[qi].upper() if qi is not None and mate.query_sequence is not None else None
        mate_bq = int(mate.query_qualities[qi]) if qi is not None and mate.query_qualities is not None else None
        status.update(mate_status="ok", mate_covered=(qi is not None), base_at_locus=base,
                      mate_bq=mate_bq, mate_start=int(mate.reference_start),
                      mate_is_rev=mate.is_reverse, mate_mapq=int(mate.mapping_quality))
        mate_report.append(status)

    # ---- 2. neighbor window mismatches: for each alt read, list non-ref
    #      mismatches vs ref-read consensus within +/-10 bp of the locus ----
    ref_base_by_pos = {}
    for dp in range(POS0 - 10, POS0 + 11):
        bases = {}
        for aln, qpos in pileup_col(tumor, dp):
            b = aln.query_sequence[qpos].upper()
            bases[b] = bases.get(b, 0) + 1
        ref_base_by_pos[dp] = max(bases, key=bases.get) if bases else None
    window = []
    for aln, qpos in alt_entries:
        mm = []
        refp = aln.reference_start
        qi = 0
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(ln):
                    gp = refp + k
                    if abs(gp - POS0) <= 10 and qi + k < len(aln.query_sequence):
                        gbase = aln.query_sequence[qi + k].upper()
                        cons = ref_base_by_pos.get(gp)
                        if cons and gbase != cons and gp != POS0:
                            mm.append(dict(pos=gp + 1, from_base=cons, to_base=gbase))
                qi += ln; refp += ln
            elif op == 1:
                qi += ln
            elif op == 4:
                qi += ln
            elif op in (2, 3):
                refp += ln
        window.append(dict(qname=aln.query_name, extra_mismatches=mm))

    # same scan for a sample of ref reads (background mismatch rate)
    ref_mm = []
    for aln, qpos in ref_entries[:76]:
        mm = 0
        refp = aln.reference_start
        qi = 0
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(ln):
                    gp = refp + k
                    if abs(gp - POS0) <= 10 and qi + k < len(aln.query_sequence):
                        gbase = aln.query_sequence[qi + k].upper()
                        cons = ref_base_by_pos.get(gp)
                        if cons and gbase != cons and gp != POS0:
                            mm += 1
                qi += ln; refp += ln
            elif op == 1:
                qi += ln
            elif op == 4:
                qi += ln
            elif op in (2, 3):
                refp += ln
        ref_mm.append(mm)

    # ---- 3. per-alt-read detail ----
    detail = []
    for aln, qpos in alt_entries:
        qlen = aln.query_length or len(aln.query_sequence)
        bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
        ctx = aln.query_sequence[max(0, qpos - 2): qpos + 3].upper() if qpos + 3 <= len(aln.query_sequence) else None
        detail.append(dict(qname=aln.query_name, qpos=qpos, qlen=qlen, dist_to_left=qpos,
                           dist_to_right=qlen - 1 - qpos, bq=bq, mapq=int(aln.mapping_quality),
                           is_dup=aln.is_duplicate, is_rev=aln.is_reverse,
                           context=ctx))

    # ---- 5. dedup support ----
    ndup_alt = sum(1 for aln, _ in alt_entries if aln.is_duplicate)
    alt_nondup = len(alt_entries) - ndup_alt
    nondup_starts = len({int(aln.reference_start) for aln, _ in alt_entries if not aln.is_duplicate})
    rev_nondup = sum(1 for aln, _ in alt_entries if not aln.is_duplicate and aln.is_reverse)
    fwd_nondup = sum(1 for aln, _ in alt_entries if not aln.is_duplicate and not aln.is_reverse)

    out = dict(
        variant_id="VAR0099",
        alt_reads_total_primary=len(alt_entries),
        alt_dup_marked_reads=dup_info,
        mate_report=mate_report,
        neighbor_window_extra_mismatches_alt_reads=window,
        ref_reads_background_mismatch_in_window=dict(
            reads_scanned=len(ref_mm), mean=round(float(st.mean(ref_mm)), 3) if ref_mm else None,
            max=max(ref_mm) if ref_mm else None,
            frac_with_any=round(sum(1 for m in ref_mm if m > 0) / len(ref_mm), 3) if ref_mm else None),
        alt_read_detail=detail,
        neighbor_reference_consensus={str(dp + 1): ref_base_by_pos[dp]
                                      for dp in sorted(ref_base_by_pos)},
    )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))
    tumor.close()


if __name__ == "__main__":
    main()