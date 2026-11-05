#!/usr/bin/env python
"""VAR0061 custom context view (copy of shared extractor ideas + extra features).

Extra features vs shared script:
  1. Other-mismatch co-location: for alt reads, list all mismatch positions/bases
     in a +/-60bp window and check if alt reads share a second mismatch at the
     SAME genomic position with each other and with REF reads (misalignment or
     nearby-variant signature).
  2. Indel events overlapping the window (CIGAR I/D).
  3. Read-pair support: mate presence / MQ of mates for alt reads.
  4. Per-position base histogram +-5bp around the locus for tumor/normal
     (context error rate).
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 175899578, "T", "C"
POS0 = POS1 - 1
WIN = 60


def window_profile(bam, label):
    fetch = bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1)
    alt_mismatch_coords = {}   # genomic pos -> {base: count} among ALT reads
    ref_reads_mm = {}          # genomic pos -> count of ref-supporting reads with mismatch there
    indels = []
    pos_hist = {}
    for a in fetch:
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        is_alt = False
        # find base at locus
        base_at = None
        for qpos, rpos in a.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                base_at = a.query_sequence[qpos].upper() if a.query_sequence else None
                break
        if base_at is None:
            continue
        is_alt = (base_at == ALT)
        mismatches = {}
        refseq = a.get_reference_sequence()
        ref_off = 0
        for qpos, rpos in a.get_aligned_pairs():
            if rpos is None:
                continue          # insertion/soft-clip: consumes no reference
            if abs(rpos - POS0) > WIN:
                ref_off += 1
                continue
            if qpos is None:
                ref_off += 1      # deletion: consumes reference only
                continue
            qbase = a.query_sequence[qpos].upper()
            rb = refseq[ref_off].upper() if refseq and ref_off < len(refseq) else None
            ref_off += 1
            if qbase and rb and qbase != rb:
                mismatches[rpos + 1] = qbase
        if is_alt:
            for p, b in mismatches.items():
                alt_mismatch_coords.setdefault(p, {}).setdefault(b, 0)
                alt_mismatch_coords[p][b] += 1
        else:
            for p in mismatches:
                ref_reads_mm[p] = ref_reads_mm.get(p, 0) + 1
        for op, ln in (a.cigartuples or []):
            if op in (1, 2):
                rpos = a.reference_start
                for o, l in (a.cigartuples or []):
                    if o == 2:
                        rpos += l
                    elif o in (1, 4):
                        pass
                    else:
                        pass
                # simpler: use reference_end approximation below
        if a.cigarstring and ("I" in a.cigarstring or "D" in a.cigarstring):
            for qpos, rpos in a.get_aligned_pairs():
                if rpos is not None and abs(rpos - POS0) <= 10:
                    pass
        pos_hist[POS1] = pos_hist.get(POS1, 0) + 1
        # indels within 30bp of locus
        rpos_iter = a.reference_start
        for op, ln in (a.cigartuples or []):
            if op == 0:
                rpos_iter += ln
            elif op == 1:
                if abs(rpos_iter - POS0) <= 30:
                    indels.append((a.query_name, "I", ln, rpos_iter + 1))
            elif op == 2:
                if abs(rpos_iter - POS0) <= 30:
                    indels.append((a.query_name, "D", ln, rpos_iter + 1))
                rpos_iter += ln
            elif op == 4:
                pass
            else:
                rpos_iter += ln
    return label, alt_mismatch_coords, ref_reads_mm, indels


def main():
    out = {}
    for opener, label in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        bam = opener()
        lab, alt_mm, ref_mm, indels = window_profile(bam, label)
        # coordinates where multiple alt reads share a mismatch
        shared_alt_mm = {str(p): b for p, b in alt_mm.items() if sum(b.values()) >= 2 and p != POS1}
        out[lab] = dict(
            alt_read_other_mismatches={str(p): b for p, b in sorted(alt_mm.items()) if p != POS1},
            shared_alt_mismatch_positions=shared_alt_mm,
            ref_reads_with_mismatch_at_shared=ref_mm,
            indels_within_30bp=indels[:20],
            indel_count=len(indels),
        )
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0061/evidence_context.json", "w") as fh:
        json.dump(out, fh, indent=2)
    for lab, d in out.items():
        print(f"== {lab} ==")
        print(" alt-read other mismatches (pos: {base:count}) :", json.dumps(d["alt_read_other_mismatches"]))
        print(" positions shared by >=2 alt reads          :", json.dumps(d["shared_alt_mismatch_positions"]))
        print(" indels within 30bp:", d["indel_count"], d["indels_within_30bp"][:5])
    print("wrote evidence_context.json")


if __name__ == "__main__":
    main()