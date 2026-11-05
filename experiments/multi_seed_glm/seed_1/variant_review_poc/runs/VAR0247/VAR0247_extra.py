#!/usr/bin/env python
"""Extra read-level features for VAR0247 chr14:99883204 G>T (custom, non-shared).

Only reads the alignment files via bam_access. No verdict code.
Reports:
  * alt-read identity: qname, read1/read2, reverse, mate positions (are any alt
    reads mate-pairs of the same fragment?)
  * per-alt-read full mismatch list via MD tag (offset from read start, ref base,
    read base, base quality) -> is the alt allele accompanied by a cluster of
    other mismatches (misalignment/paralog signature)?
  * ref-read baseline NM distribution and where ref-read mismatches fall.
  * mismatches in a +/-30 bp window on the alt reads, to see if the alt reads
    carry a shared neighboring mismatch haplotype.
"""
import sys, collections
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 99883204, "G", "T"
POS0 = POS1 - 1

def md_mismatches(aln):
    """[(offset_from_read_start, ref_off_from_start, refbase, readbase, bq)] via MD tag."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None  # MD unavailable -> caller falls back to NM
    seq = aln.query_sequence or ""
    quals = aln.query_qualities
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    ridx = 0
    num = ""
    qidx = 0
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
            i += 1
            continue
        n = int(num) if num else 0
        num = ""
        ridx += n
        qidx += n
        if c in "ACGTN":
            rb = c if not aln.is_reverse else comp.get(c, c)
            qpos = qidx if not aln.is_reverse else len(seq) - 1 - qidx
            bq = int(quals[qpos]) if quals is not None else None
            out.append((qpos, ridx, c, seq[qidx], bq))
            ridx += 1
            qidx += 1
        elif c == "^":
            i += 1
            while i < len(md) and md[i].isalpha():
                i += 1
            ridx += 1  # placeholder; deletion not needed for SNV review
        i += 1
    return out

def gather(bam):
    alts, refs = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = a.query_sequence[qpos].upper()
            if base == ALT:
                alts.append(a)
            elif base == REF:
                refs.append(a)
    return alts, refs

def report(label, alts, refs):
    print(f"===== {label} =====")
    print(f"alt_count(prim)={len(alts)} ref_count(prim)={len(refs)}")
    alt_info = []
    for a in alts:
        qpos = None
        print(f" ALT qname={a.query_name} r1={a.is_read1} r2={a.is_read2} rev={a.is_reverse} "
              f"mapq={a.mapping_quality} qlen={a.query_length} start={a.reference_start} "
              f"tlen={a.template_length} mate={a.next_reference_start} mate_revstrand_unk={a.mate_is_reverse} ")
        mm = md_mismatches(a)
        if mm is None:
            print("   MD tag unavailable")
            continue
        print(f"   mismatches n={len(mm)}: {mm}")
        alt_info.append((a.query_name, mm))
    print(f" unique alt qnames={len(set(a.query_name for a in alts))} of {len(alts)}")
    ref_mis_at = collections.Counter()
    ref_nm = []
    for r in refs:
        mm = md_mismatches(r)
        if mm is None:
            continue
        ref_nm.append(len(mm))
        for _, ridx, _, _, _ in mm:
            ref_mis_at[ridx] += 1
    if ref_nm:
        ref_nm.sort()
        print(f" ref NM: n={len(ref_nm)} median={st.median(ref_nm)} mean={round(st.mean(ref_nm),2)} "
              f"min={ref_nm[0]} max={ref_nm[-1]}")
        # ref-offset mismatches most frequent (shared positions across reads indicate
        # a locally repeated/reference-error region)
        print(" ref mismatch top ref-offsets (cumulative over reads):", ref_mis_at.most_common(12))
    print()

def main():
    report("TUMOR", *gather(bam_access.open_tumor()))
    report("NORMAL", *gather(bam_access.open_normal()))

if __name__ == "__main__":
    main()