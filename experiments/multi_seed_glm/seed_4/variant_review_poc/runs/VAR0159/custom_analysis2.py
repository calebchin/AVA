#!/usr/bin/env python
"""Second custom view: mate/strand convention, background NM of ref reads,
flanking consensus sequence, and per-read tile info for VAR0159."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1, REF, ALT = "chr3", 188956628, "G", "T"
POS0 = POS1 - 1
FLANK = 15
BAM_ARGS = dict(stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                ignore_overlaps=False)


def main():
    # flanking consensus sequence (tumor + normal agree?)
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        lo, hi = POS0 - FLANK, POS0 + FLANK + 1
        seq_by_pos = {p: collections.Counter() for p in range(lo, hi)}
        for col in bam.pileup(CHROM, lo, hi, **BAM_ARGS):
            if not (lo <= col.reference_pos < hi):
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                seq_by_pos[col.reference_pos][aln.query_sequence[qpos].upper()] += 1
        seq = "".join(seq_by_pos[p].most_common(1)[0][0] for p in range(lo, hi))
        print(f"{label} flank +/-15 ({POS1-FLANK}..{POS1+FLANK}): {seq}")
        print(f"   site counts: {dict(seq_by_pos[POS0])}")
        bam.close()

    # tumor: strand x read1/read2 x ref/alt cross-tab, background NM & BQ of ref reads
    bam = bam_access.open_tumor()
    ct = collections.Counter()
    ref_nm, ref_bq = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, **BAM_ARGS):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            strand = "fwd" if not aln.is_reverse else "rev"
            mate = "r1" if aln.is_read1 else "r2"
            ct[(base, strand, mate)] += 1
            if base == REF:
                ref_nm.append(int(aln.get_tag("NM")))
                ref_bq.append(bq)
    bam.close()
    print("tumor (base,strand,mate) counts:", dict(ct))
    import statistics as st
    print(f"tumor ref-read NM: med={st.median(ref_nm)} mean={st.mean(ref_nm):.2f} n={len(ref_nm)}")
    print(f"tumor ref-read BQ at site: med={st.median(ref_bq)} mean={st.mean(ref_bq):.1f}")

    # normal cross-tab
    bam = bam_access.open_normal()
    cn = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, **BAM_ARGS):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            strand = "fwd" if not aln.is_reverse else "rev"
            mate = "r1" if aln.is_read1 else "r2"
            cn[(base, strand, mate)] += 1
    bam.close()
    print("normal (base,strand,mate) counts:", dict(cn))


if __name__ == "__main__":
    main()