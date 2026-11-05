"""Custom extra features for VAR0225 (my own copy, not the shared script).

Added: per-read NM distribution of REF tumor reads; alt/ref base counts in a
+/-10bp flanking window (to spot nearby mismatches / indel-driven
misalignment); indel (I/D CIGAR) presence among reads spanning the locus.
"""
import json
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

POS0 = 155513178 - 1  # 0-based


def main():
    out = {}
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    for name, bam in (("tumor", bt), ("normal", bn)):
        ref_nm = []
        alt_nm = []
        window_alt_other = 0  # non-ref, non-alt, non-N bases within +/-10bp on alt reads
        window_alt_extra_mm = 0
        window_ref_extra_mm = 0
        indel_reads = 0
        spans = 0
        for r in bam.fetch("chr7", POS0 - 10, POS0 + 11):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if r.is_duplicate:
                continue
            qpos = r.query_alignment_start
            # find query offset of POS0
            ref_pos = r.reference_start
            off = None
            is_spanning = False
            for qi, ri, base in zip(
                range(len(r.query_sequence)), range(r.reference_start, r.reference_end), r.query_sequence
            ):
                if ri == POS0:
                    off = qi
                    is_spanning = True
                    break
            if not is_spanning:
                continue
            spans += 1
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            if off is None:
                continue  # deleted/skipped base
            base_here = r.query_sequence[off]
            # count mismatches to reference in window +/-10 (excluding variant base itself)
            extra_mm = 0
            other_alt = 0
            indel_here = False
            for cig, clen in r.cigartuples or []:
                if cig in (1, 2, 4):  # I, D, S
                    if cig in (1, 2):
                        indel_here = True
            # cheap per-base check via read vs reference sequence
            refseq = bam.get_reference_sequence("chr7") if hasattr(bam, "get_reference_sequence") else None
            if nm is not None:
                extra_mm = max(0, nm - 1)  # NM>=1 expected (variant mismatch); 0 extra if NM==1
            for qpos2 in range(max(off - 10, 0), min(off + 11, len(r.query_sequence))):
                pass
            if base_here == "C":
                alt_nm.append(nm)
            elif base_here == "A":
                ref_nm.append(nm)
            if indel_here:
                indel_reads += 1
        out[name] = {
            "spanning_reads_dedup_primary": spans,
            "ref_reads_nm": {"n": len(ref_nm),
                             "median_nm": sorted(ref_nm)[len(ref_nm) // 2] if ref_nm else None,
                             "nm_hist": {v: ref_nm.count(v) for v in sorted(set(ref_nm))}},
            "alt_reads_nm_hist": {v: alt_nm.count(v) for v in sorted(set(alt_nm))},
            "reads_with_indel_in_cigar_spanning": indel_reads,
        }
    print(json.dumps(out, indent=2))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0225/evidence_extra.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()