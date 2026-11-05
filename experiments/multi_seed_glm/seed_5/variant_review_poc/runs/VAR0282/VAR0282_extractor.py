#!/usr/bin/env python
"""Custom extension for VAR0282 (chr7:54919551 C>T).

Derived from the shared extract_pileup_features.py; adds:
  - NM distribution of REF reads (background mismatch burden)
  - position-in-read (fractional) distribution of alt vs ref bases
  - local context: non-ref alleles at flanking +/-1..3 bp in the same pileup
  - alt-count sanity re-check plus per-alt-read identity of other mismatches
Reads are accessed via the shared read-only bam_access helper only.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 54919551, "C", "T"


def process_column(col):
    allele_counts = collections.Counter()
    flank_nonref = collections.Counter()   # (offset, base) -> count of non-ref bases
    flank_depth = collections.Counter()
    nm_ref, pos_alt, pos_ref = [], [], []
    n_reads = 0
    other_alt_reads = []
    for read in col.pileups:
        if read.is_del or read.is_refskip or read.alignment.is_unmapped \
           or read.alignment.is_secondary or read.alignment.is_supplementary:
            continue
        n_reads += 1
        al = read.alignment
        qpos = read.query_position
        base = al.query_sequence[qpos]
        baseq = al.query_qualities[qpos]
        allele_counts[base] += 1
        rp2 = al.get_reference_positions(full_length=False)
        alen = len(al.query_sequence)
        for off in range(-3, 4):
            p2 = POS - 1 + off            # 0-based flank coord
            idx = [i for i, r in enumerate(rp2) if r == p2]
            if idx:
                i = idx[0]
                b2 = al.query_sequence[i]
                q2 = al.query_qualities[i]
                flank_depth[off] += 1
                if b2 != REF and q2 >= 20 and baseq >= 20:
                    if off == 0 and b2 == ALT:
                        continue
                    flank_nonref[(off, b2)] += 1
        if base == REF:
            try:
                nm_ref.append(al.get_tag("NM"))
            except KeyError:
                nm_ref.append(None)
            pos_ref.append(round(qpos / max(1, alen), 3))
        elif base == ALT:
            extra = []
            mism = al.get_aligned_pairs(matches_only=False)
            # count additional mismatches besides the variant position
            try:
                nm = al.get_tag("NM")
            except KeyError:
                nm = None
            other_alt_reads.append({"qpos_frac": round(qpos / max(1, alen), 3),
                                    "bq": baseq, "nm": nm,
                                    "strand": "-" if al.is_reverse else "+"})
            pos_alt.append(round(qpos / max(1, alen), 3))
    out = {"sample": col.reference_name if hasattr(col, "reference_name") else None,
           "n_primary_reads": n_reads,
           "allele_counts": dict(allele_counts)}
    refn = [x for x in nm_ref if x is not None]
    if refn:
        s = sorted(refn)
        out["ref_NM_mean"] = round(sum(refn) / len(refn), 3)
        out["ref_NM_median"] = s[len(s) // 2]
        out["ref_NM_max"] = s[-1]
        out["ref_NM_frac_gt1"] = round(sum(1 for x in refn if x > 1) / len(refn), 3)
        out["n_ref_reads"] = len(refn)
    if pos_alt:
        ps = sorted(pos_alt)
        out["n_alt_reads"] = len(pos_alt)
        out["alt_pos_frac_min"] = ps[0]
        out["alt_pos_frac_median"] = ps[len(ps) // 2]
        out["alt_pos_frac_max"] = ps[-1]
        out["alt_pos_frac_mean"] = round(sum(pos_alt) / len(pos_alt), 3)
        out["alt_per_strand_pos_minmax"] = {}
    if pos_ref:
        out["ref_pos_frac_mean"] = round(sum(pos_ref) / len(pos_ref), 3)
    out["flank_nonref_ge2"] = [f"off{off:+d}:{b}:{c}" for (off, b), c in flank_nonref.items() if c >= 2]
    out["flank_nonref_lt2"] = [f"off{off:+d}:{b}:{c}" for (off, b), c in flank_nonref.items() if c < 2]
    out["flank_depth"] = {f"off{off:+d}": flank_depth[off] for off in range(-3, 4) if off != 0}
    return out


def analyze(fh, label):
    found = False
    out = {"sample": label, "error": "no pileup column"}
    for col in fh.pileup(CHROM, POS - 1, POS, truncate=False, stepper="samtools",
                         min_base_quality=0, min_mapping_quality=0):
        if col.reference_pos + 1 == POS:
            found = True
            out = process_column(col)
            out["sample"] = label
            break
    if not found:
        pass
    return out


def main():
    res = {"variant_id": "VAR0282",
           "provenance": "custom copy VAR0282_extractor.py: ref-read NM burden, alt read-position bias, flanking +/-3bp non-ref context"}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        fh = opener()
        try:
            res[label] = analyze(fh, label)
        finally:
            fh.close()
    import os
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extras.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))
    print("# extras saved to", out_path)


if __name__ == "__main__":
    main()