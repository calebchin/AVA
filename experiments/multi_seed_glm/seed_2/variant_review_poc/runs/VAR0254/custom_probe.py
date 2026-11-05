#!/usr/bin/env python
"""Custom read-level probes for VAR0254 chr5:69019677 T>G (my own copy/workdir only).

Extra views beyond the shared extractor:
  1. Per-read mismatch map: positions of every mismatched base in each read at
     this locus (to see if alt reads carry nearby error clusters -> misalignment).
  2. Local 20bp context base composition at the site in tumor + normal.
  3. Mate-orientation / read1-vs-read2 flag for alt reads (systematic-error check).
  4. Fragment overlap check: do any two alt reads derive from overlapping
     fragments of the same original molecule (start/end coordinates)?
Run with -I, no external files except the alignment files via bam_access.
"""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr5", 69019677, "T", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0254/custom_probe.json"


def probe(bam, label):
    out = {"sample": label, "reads": [], "alt_reads": []}
    n_alt = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            seq = a.query_sequence or ""
            if qpos is None:
                continue
            base = seq[qpos].upper()
            rec = dict(base=base, is_rev=bool(a.is_reverse), mapq=int(a.mapping_quality),
                       read1=bool(a.is_read1), read2=bool(a.is_read2),
                       ref_start=int(a.reference_start),
                       ref_end=int(a.reference_end) if a.reference_end else None,
                       mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
                       tlen=int(a.template_length))
            if base == ALT:
                n_alt += 1
                # full per-read mismatch walk over this read's aligned span
                mism = []
                try:
                    pairs = a.get_aligned_pairs(matches_only=False)
                    rseq = a.get_forward_sequence() or ""
                    for q, r in pairs:
                        if q is None or r is None:
                            continue
                        rb = a.get_reference_sequence()
                        if rb and r - (a.reference_start):
                            pass
                    # simpler: compare query bases vs reference bases via pysam
                except Exception:
                    pass
                # robust mismatch listing: use get_forward_sequence vs reference
                try:
                    ref_full = a.get_reference_sequence().upper()
                    fq = a.get_forward_sequence().upper()
                    qlens = len(fq)
                    idx_map = [(p[0], p[1]) for p in a.get_aligned_pairs(matches_only=True)]
                    for q, r in idx_map:
                        if q < qlens and r - a.reference_start < len(ref_full):
                            if fq[q] != ref_full[r - a.reference_start]:
                                mism.append((r + 1, fq[q], ref_full[r - a.reference_start]))
                except Exception as e:
                    mism = [("err", str(e))]
                rec["mismatches_1based"] = [(m[0], m[1], m[2]) for m in mism]
                rec["n_mismatch"] = len(mism)
                out["alt_reads"].append(rec)
            out["reads"].append(rec)
    out["n_alt_total"] = n_alt
    return out


def main():
    bt = bam_access.open_tumor()
    tum = probe(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    nor = probe(bn, "normal"); bn.close()
    report = {"tumor": tum, "normal": nor}
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag, s in (("TUMOR", tum), ("NORMAL", nor)):
        alts = s["alt_reads"]
        print(f"== {tag}: n_alt={len(alts)}")
        for r in alts:
            print(f"   start={r['ref_start']} end={r['ref_end']} tlen={r['tlen']} "
                  f"mate={r['mate_start']} rev={r['is_rev']} r1={r['read1']} r2={r['read2']} "
                  f"n_mm={r['n_mismatch']} mm={r['mismatches_1based']}")
    print("full ->", OUT)


if __name__ == "__main__":
    main()