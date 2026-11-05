#!/usr/bin/env python
"""Custom read-context probe v2 for VAR0280 (chr11:1690549 C>G).

No reference FASTA is exposed by bam_access, so mismatches are benchmarked
against the per-position pileup consensus (dominated by ref-supporting reads).

Questions this probe answers, beyond the shared extractor:
  A. Is alt-read end clustering a property of the ALT reads only, or of ALL
     reads covering the site (fragment geometry)? -> end_dist histogram for
     ref vs alt reads, both strands separately.
  B. Mate-pair concordance: for each alt read, does its mate overlap the site,
     and if so what does the mate call there? (Real het/som SNV -> mates agree
     on overlapping fragments; read-level error -> mate disagrees.)
  C. Neighborhood context: per-position consensus counts in +-15bp; alt-base
     (or other-base) clusters near read ends would indicate end-misalignment.
  D. For alt reads, base quality at position vs that read's quality curve
     (is the alt base located where this read's own BQ is decaying?).
"""
import json, statistics as st
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr11", 1690549, "C", "G"
POS0 = POS1 - 1


def sample(bam, tag):
    # ---- A: pileup at site, all reads, with end_dist + qpos
    site_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if qp is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length
            site_reads.append(dict(
                base=aln.query_sequence[qp].upper(),
                end_dist=min(qp, qlen - 1 - qp),
                from_left=qp, read_len=qlen,
                strand="-" if aln.is_reverse else "+",
                mapq=int(aln.mapping_quality),
                name=aln.query_name,
                ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end),
            ))

    # ---- B: mates. Build dict of primary reads that overlap site, keyed by name
    # (both mates of an overlapping fragment appear in the pileup; pair them up)
    by_name = {}
    for r in site_reads:
        by_name.setdefault(r["name"], []).append(r)
    mates = []
    for name, rs in by_name.items():
        if len(rs) > 1:
            mates.append(dict(name=name, calls=[r["base"] for r in rs],
                              strands=[r["strand"] for r in rs]))

    # ---- C: neighborhood consensus +-15bp with end-binned other-base rate
    window = []
    for col in bam.pileup(CHROM, POS0 - 15, POS0 + 16, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        end_other = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                counts["del"] = counts.get("del", 0) + 1
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
            qlen = aln.query_length
            if b not in ("C",):
                end_other.append(min(qp, qlen - 1 - qp))
        window.append(dict(pos=col.reference_pos + 1,
                           counts=sorted(counts.items(), key=lambda x: -x[1]),
                           n_other=len(end_other),
                           other_end_med=st.median(end_other) if end_other else None))

    # ---- D: alt reads' own BQ curve (alt base BQ vs read median BQ, end-BQ decay)
    alt_detail = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() != ALT:
                continue
            q = aln.query_qualities
            bq_at = int(q[qp])
            med = float(st.median(list(q)))
            tail = min(qp, aln.query_length - 1 - qp)
            # BQ of last 5 bases on the side of the alt base
            if qp < aln.query_length / 2:
                side_end = [1, 2, 3, 4, 5]
                tail_bqs = [int(q[max(0, min(side_end) ) - 1])] if False else [int(q[i]) for i in range(0, min(5, qp + 1))]
            else:
                L = aln.query_length
                tail_bqs = [int(q[i]) for i in range(L - min(5, L - qp), L)]
            alt_detail.append(dict(
                name=aln.query_name, strand="-" if aln.is_reverse else "+",
                mapq=int(aln.mapping_quality), bq_alt=bq_at, bq_read_med=med,
                end_dist=tail, bq_last5_end=tuple(tail_bqs),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
            ))

    # summarize end_dist split by base
    def summarize(rs):
        out = {}
        for r in rs:
            out.setdefault(r["base"], []).append(r["end_dist"])
        return {b: dict(n=len(v), med=st.median(v), mean=round(st.mean(v), 1),
                        le5=sum(1 for x in v if x <= 5), le10=sum(1 for x in v if x <= 10),
                        list=sorted(v)) for b, v in out.items()}

    return dict(tag=tag,
                base_enddist=summarize(site_reads),
                strand_x_end={r["strand"] + "_" + r["base"] for r in site_reads},
                overlapping_mates=mates,
                window=window,
                alt_detail=alt_detail)


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out[tag] = sample(bam, tag)
        bam.close()
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0280/probe2_output.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("# wrote", path)
    for tag in ("tumor", "normal"):
        s = out[tag]
        print(f"== {tag} end_dist by base: {json.dumps(s['base_enddist'])}")
        print(f"== {tag} overlapping mate pairs: {json.dumps(s['overlapping_mates'])}")
        print(f"== {tag} alt reads detail: {json.dumps(s['alt_detail'], default=str)}")
        w = [f"{p['pos']}:{dict(p['counts'])}" for p in s["window"]]
        print(f"== {tag} window: " + " | ".join(w))


if __name__ == "__main__":
    main()