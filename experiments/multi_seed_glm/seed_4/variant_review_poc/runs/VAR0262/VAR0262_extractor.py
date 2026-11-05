"""Custom read-level view for VAR0262 chr14:32742922 C>T (copy of features + extras).

Changes vs shared extractor:
  - NM distribution of REF reads (baseline comparison vs alt NM)
  - aligned span / distance of the site from each read end (left & right separately)
  - +/-60bp window pileup listing any neighboring minor-allele signal (context)
  - read names for alt reads (to spot duplicate fragments)
"""
import collections
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 32742922, "C", "T"
WINDOW = 60


def main():
    tf, nf = open_tumor(), open_normal()
    pos0 = POS - 1

    for name, f in (("TUMOR", tf), ("NORMAL", nf)):
        print(f"===== {name} =====")
        # window pileup
        wcounts = {}
        for col in f.pileup(CHROM, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                            stepper="nofilter", min_base_quality=0):
            c = collections.Counter()
            for r in col.pileups:
                a = r.alignment
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                if r.is_del or r.is_refskip:
                    c["*"] += 1
                    continue
                if r.query_position is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[r.query_position]
                bq = a.query_qualities[r.query_position] if a.query_qualities is not None else -1
                c[b if bq >= 15 else "low" + b] += 1
            wcounts[col.reference_pos] = dict(c)
        site = wcounts.get(pos0, {})
        print(f"  SITE {POS}: {site}")
        refb = max(((k, v) for k, v in site.items() if not k.startswith("low")), key=lambda x: x[1])[0]
        print(f"  window-majority ref allele guess: {refb}")
        for p in sorted(wcounts):
            if p == pos0:
                continue
            c = wcounts[p]
            nonref = sum(v for k, v in c.items() if k not in (refb,) and not k.startswith("low" + refb))
            if nonref >= 3:
                print(f"  pos {p+1} (offset {p-pos0:+d}): {c}")

        ref_reads, alt_reads = [], []
        for r in f.fetch(CHROM, pos0, pos0 + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            full = r.get_reference_positions(full_length=True)
            b = bq = None
            for i, p in enumerate(full):
                if p == pos0:
                    b = r.query_sequence[i]
                    bq = int(r.query_qualities[i])
                    break
            if b is None:
                continue
            rec = dict(qname=r.qname, start=r.reference_start + 1,
                       strand="-" if r.is_reverse else "+", mapq=r.mapping_quality,
                       base=b, bq=bq, read_len=len(r.query_sequence),
                       nm=r.get_tag("NM") if r.has_tag("NM") else None,
                       dup=r.is_duplicate,
                       dist_left=pos0 - r.reference_start,
                       dist_right=r.reference_end - 1 - pos0,
                       aln_span=(r.reference_start + 1, r.reference_end))
            (ref_reads if b == REF else alt_reads if b == ALT else []).append(rec)
            if b == REF:
                pass
        nms = sorted(r["nm"] for r in ref_reads if r["nm"] is not None)
        if nms:
            import statistics
            print(f"  REF n={len(ref_reads)} NM median={statistics.median(nms)} mean={sum(nms)/len(nms):.2f} "
                  f"dist={collections.Counter(nms)}")
        print(f"  ALT n={len(alt_reads)}")
        for r in sorted(alt_reads, key=lambda x: (x["start"], x["qname"])):
            print("   ", r)

    tf.close(); nf.close()


main()