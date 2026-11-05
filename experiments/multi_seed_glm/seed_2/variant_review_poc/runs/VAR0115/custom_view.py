#!/usr/bin/env python
"""Custom read-level views for VAR0115 (chr19:55767455 T>A), built on bam_access only."""
import os, sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from scipy.stats import fisher_exact

CHROM, POS1, REF, ALT = "chr19", 55767455, "T", "A"
POS0 = POS1 - 1
W = 30  # window for flanking mismatch context


def mismatch_positions(aln):
    """list of (ref_pos1, base) mismatched columns in [POS0-W, POS0+W+1) using get_matches."""
    out = []
    try:
        for rp, base in aln.get_aligned_pairs(with_seq=False):
            pass
    except Exception:
        pass
    # use pair iterator with sequence: simpler manual approach
    seq = aln.query_sequence
    if seq is None:
        return out
    for qp, refp in aln.get_aligned_pairs(matches_only=True):
        if refp is None or qp is None:
            continue
        if rp_window(refp):
            b = seq[qp].upper()
            refb = aln.get_reference_sequence().upper()[refp - aln.reference_start] if False else None
            out.append((refp, b))
    return out


def rp_window(p):
    return (POS0 - W) <= p < (POS0 + W + 1)


def main():
    res = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # 1) Fisher tumor vs normal handled outside; here collect per-read details
        ref_reads, alt_reads = [], []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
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
                rec = dict(base=base, mapq=int(aln.mapping_quality),
                           rev=bool(aln.is_reverse), start=int(aln.reference_start),
                           nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                           len=(aln.query_length or len(aln.query_sequence)))
                # count flanking-window mismatches vs reference bases (skip the variant column itself)
                fl = 0
                other_mismatch_bases = collections.Counter()
                try:
                    refseq = bam.get_reference_sequence(CHROM)
                except Exception:
                    refseq = None
                for qp, refp in aln.get_aligned_pairs(matches_only=True):
                    if refp is None or qp is None:
                        continue
                    if refp == POS0:
                        continue
                    if rp_window(refp):
                        b = aln.query_sequence[qp].upper()
                        if refseq is not None:
                            rb = refseq[refp].upper()
                        else:
                            rb = None
                        if rb is None or b != rb:
                            fl += 1
                            other_mismatch_bases[b] += 1
                rec["flank_mismatches"] = fl
                rec["flank_mm_bases"] = dict(other_mismatch_bases)
                if base == REF:
                    ref_reads.append(rec)
                elif base == ALT:
                    alt_reads.append(rec)
        bam.close()
        res[label] = dict(ref_n=len(ref_reads), alt_n=len(alt_reads),
                          alt_reads=alt_reads,
                          ref_mapq_hist=collections.Counter(r["mapq"] for r in ref_reads),
                          alt_mapq_hist=collections.Counter(r["mapq"] for r in alt_reads),
                          ref_flank_mm=collections.Counter(r["flank_mismatches"] for r in ref_reads),
                          alt_flank_mm=collections.Counter(r["flank_mismatches"] for r in alt_reads))
    # Fisher tumor vs normal alt rate
    t, n = res["tumor"], res["normal"]
    odds, p = fisher_exact([[t["alt_n"], t["ref_n"]], [n["alt_n"], n["ref_n"]]])
    res["fisher_tumor_vs_normal"] = dict(odds=round(odds, 3), p=round(float(p), 5))
    json.dump(res, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0115/custom_view.json", "w"),
              indent=2, default=lambda o: dict(o) if isinstance(o, collections.Counter) else str(o))
    # console summary
    for label in ("tumor", "normal"):
        r = res[label]
        print(f"== {label}: ref={r['ref_n']} alt={r['alt_n']}")
        print("  ref MQ hist:", sorted(dict(r['ref_mapq_hist']).items(), key=lambda x: -x[1])[:8])
        print("  alt MQ hist:", sorted(dict(r['alt_mapq_hist']).items()))
        print("  ref flank_mm hist:", dict(r["ref_flank_mm"]))
        print("  alt flank_mm hist:", dict(r["alt_flank_mm"]))
        for a in r["alt_reads"]:
            print(f"   alt read: base={a['base']} MQ={a['mapq']} rev={a['rev']} start={a['start']} NM={a['nm']} len={a['len']} flankMM={a['flank_mismatches']} mm={a['flank_mm_bases']}")
    print("Fisher tumor-vs-normal:", res["fisher_tumor_vs_normal"])


if __name__ == "__main__":
    main()